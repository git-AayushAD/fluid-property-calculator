"""FastAPI backend for the Dual-Engine Fluid Property Calculator (Vercel entrypoint)."""

from dataclasses import asdict
import math
from typing import Any, Dict, Literal, Optional
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from pydantic import BaseModel

from database import CompoundDatabase
from calculator import solve_state, generate_phase_envelope
from reference_engine import (
    HAS_COOLPROP,
    resolve_coolprop_name,
    calculate_coolprop,
    get_reference_constants,
)

app = FastAPI(title="Fluid Property Calculator API", version="1.0.0")

# Allow requests from GitHub Pages and local testing
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],  # After deployment, you can lock this to ["https://<username>.github.io"]
    allow_credentials=False,
    allow_methods=["GET", "POST", "OPTIONS"],
    allow_headers=["*"],
)

db = CompoundDatabase()


class CalculateRequest(BaseModel):
    compound: str
    mode: Literal["dual", "pr", "coolprop"] = "dual"
    key1: Literal["T", "P", "D", "Q", "H", "S", "U"]
    val1: float
    key2: Literal["T", "P", "D", "Q", "H", "S", "U"]
    val2: float


def _sanitize(obj: Any) -> Any:
    """Replace NaN/Inf floats with None so JSON serialization never fails."""
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: _sanitize(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_sanitize(v) for v in obj]
    return obj


@app.get("/")
def health_check() -> Dict[str, Any]:
    return {
        "status": "ok",
        "compounds_loaded": len(db.list_compounds()),
        "coolprop_available": HAS_COOLPROP,
    }


@app.get("/api/compounds")
def get_compounds() -> Dict[str, Any]:
    return {"compounds": db.list_compounds()}


@app.get("/api/constants/{compound_name}")
def get_constants(compound_name: str) -> Dict[str, Any]:
    try:
        comp = db.get_compound(compound_name)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc))

    cp_fluid = resolve_coolprop_name(comp["name"])
    ref_consts = get_reference_constants(cp_fluid) if cp_fluid else {}

    merged = {
        "name": comp["name"],
        "formula": comp["formula"],
        "mol_wt": comp["mol_wt"],
        "R_specific_kJ_kgK": comp["R_specific_kJ_kgK"],
        "Tc": comp["Tc"],
        "Pc_bar": comp["Pc_bar"],
        "critical_density_kg_m3": ref_consts.get("critical_density_kg_m3") or comp["critical_density_kg_m3"],
        "omega": comp["omega"],
        "nbp_K": ref_consts.get("nbp_K") or comp["nbp_K"],
        "triple_point_K": ref_consts.get("triple_point_K"),
        "dipole_moment_Cm": ref_consts.get("dipole_moment_Cm"),
        "has_coolprop": bool(cp_fluid and HAS_COOLPROP),
        "coolprop_name": cp_fluid,
    }
    return _sanitize(merged)


@app.post("/api/calculate")
def calculate(req: CalculateRequest) -> Dict[str, Any]:
    if req.key1 == req.key2:
        raise HTTPException(status_code=400, detail="Condition 1 and Condition 2 must be different properties.")

    try:
        comp = db.get_compound(req.compound)
    except KeyError as exc:
        raise HTTPException(status_code=404, detail=str(exc))

    cp_fluid = resolve_coolprop_name(comp["name"])
    run_pr = req.mode in ("dual", "pr") or not cp_fluid
    run_ref = HAS_COOLPROP and bool(cp_fluid) and req.mode in ("dual", "coolprop")

    pr_data: Optional[Dict] = None
    ref_data: Optional[Dict] = None
    envelope: Optional[Dict] = None
    errors: Dict[str, str] = {}
    warnings: list[str] = []

    if req.mode != "pr" and not cp_fluid:
        warnings.append(f"{comp['name']} is not in CoolProp's Helmholtz fluid list; showing Custom PR-EOS only.")

    if run_pr and run_ref and ({"H", "S", "U"} & {req.key1, req.key2}):
        warnings.append(
            "Enthalpy/Entropy/Internal Energy inputs depend on each engine's reference datum. "
            "Use (T, P), (T, D), (P, D), (T, Q), or (P, Q) for direct side-by-side comparison."
        )

    if run_pr:
        try:
            pr_obj = solve_state(comp, req.key1, req.val1, req.key2, req.val2)
            pr_data = asdict(pr_obj)
            envelope = generate_phase_envelope(comp, n_points=30)
        except Exception as exc:
            errors["pr"] = str(exc)

    if run_ref:
        try:
            ref_obj = calculate_coolprop(cp_fluid, req.key1, req.val1, req.key2, req.val2)
            ref_data = asdict(ref_obj)
        except Exception as exc:
            errors["coolprop"] = str(exc)

    if pr_data is None and ref_data is None:
        raise HTTPException(status_code=400, detail=errors)

    return _sanitize({
        "pr": pr_data,
        "reference": ref_data,
        "phase_envelope": envelope,
        "warnings": warnings,
        "errors": errors,
    })