"""CoolProp Helmholtz Reference EOS engine with automatic compound name mapping."""

import re
from typing import Dict, Optional
from calculator import FluidProperties

try:
    import CoolProp.CoolProp as CP
    HAS_COOLPROP = True
except ImportError:
    HAS_COOLPROP = False


def _build_coolprop_index() -> Dict[str, str]:
    if not HAS_COOLPROP:
        return {}
    fluids = CP.get_global_param_string("FluidsList").split(",")
    index = {}
    for fluid in fluids:
        key = re.sub(r"[^a-z0-9]", "", fluid.lower())
        index[key] = fluid
    aliases = {
        "nbutane": "n-Butane",
        "butane": "n-Butane",
        "isobutane": "IsoButane",
        "npentane": "n-Pentane",
        "pentane": "n-Pentane",
        "isopentane": "Isopentane",
        "nhexane": "n-Hexane",
        "hexane": "n-Hexane",
        "nheptane": "n-Heptane",
        "heptane": "n-Heptane",
        "noctane": "n-Octane",
        "octane": "n-Octane",
        "ethylene": "Ethylene",
        "propylene": "Propylene",
        "carbondioxide": "CarbonDioxide",
        "carbonmonoxide": "CarbonMonoxide",
        "hydrogensulfide": "HydrogenSulfide",
        "sulfurdioxide": "SulfurDioxide",
        "sulfurhexafluoride": "SulfurHexafluoride",
        "nitrousoxide": "NitrousOxide",
        "heavywater": "HeavyWater",
        "deuteriumoxide": "HeavyWater",
    }
    for k, v in aliases.items():
        if v in fluids:
            index[k] = v
    return index


COOLPROP_INDEX = _build_coolprop_index()


def resolve_coolprop_name(compound_name: str) -> Optional[str]:
    """Return CoolProp fluid identifier if available, else None."""
    if not HAS_COOLPROP:
        return None
    key = re.sub(r"[^a-z0-9]", "", compound_name.lower())
    return COOLPROP_INDEX.get(key)


def _safe_prop(out_key: str, k1: str, v1: float, k2: str, v2: float, fluid: str) -> Optional[float]:
    try:
        val = float(CP.PropsSI(out_key, k1, v1, k2, v2, fluid))
        if val != val or abs(val) > 1e30:
            return None
        return val
    except Exception:
        return None


def _safe_trivial(out_key: str, fluid: str) -> Optional[float]:
    try:
        val = float(CP.PropsSI(out_key, fluid))
        return val if val == val else None
    except Exception:
        return None


def get_reference_constants(fluid: str) -> Dict[str, Optional[float]]:
    """Fetch pure-component constants directly from CoolProp."""
    if not HAS_COOLPROP:
        return {}
    M = _safe_trivial("M", fluid)
    R_u = _safe_trivial("gas_constant", fluid)
    p_crit = _safe_trivial("P_critical", fluid)
    return {
        "mol_wt": M * 1e3 if M else None,
        "triple_point_K": _safe_trivial("Ttriple", fluid),
        "nbp_K": _safe_prop("T", "P", 101325.0, "Q", 0.0, fluid),
        "dipole_moment_Cm": _safe_trivial("DIPOLE_MOMENT", fluid),
        "omega": _safe_trivial("acentric", fluid),
        "Tc": _safe_trivial("T_critical", fluid),
        "Pc_bar": (p_crit / 1e5) if p_crit else None,
        "critical_density_kg_m3": _safe_trivial("rhomass_critical", fluid),
        "R_specific_kJ_kgK": (R_u / (M * 1e3)) if (R_u and M) else None,
    }


def _to_cp_input(key: str, val: float):
    """Convert UI units (K, bar, kg/m³, Q, kJ/kg, kJ/(kg·K)) to CoolProp SI units."""
    mapping = {
        "T": ("T", val),
        "P": ("P", val * 1e5),
        "D": ("D", val),
        "Q": ("Q", val),
        "H": ("H", val * 1e3),
        "S": ("S", val * 1e3),
        "U": ("U", val * 1e3),
    }
    return mapping[key]


def calculate_coolprop(fluid: str, key1: str, val1: float, key2: str, val2: float) -> FluidProperties:
    """Solve fluid state using CoolProp's multiparameter Helmholtz EOS."""
    if not HAS_COOLPROP:
        raise RuntimeError("CoolProp is not installed. Run: python -m pip install CoolProp")

    k1, v1 = _to_cp_input(key1, val1)
    k2, v2 = _to_cp_input(key2, val2)

    T = CP.PropsSI("T", k1, v1, k2, v2, fluid)
    P_Pa = CP.PropsSI("P", k1, v1, k2, v2, fluid)
    rho = CP.PropsSI("D", k1, v1, k2, v2, fluid)
    H_J = CP.PropsSI("H", k1, v1, k2, v2, fluid)
    U_J = CP.PropsSI("U", k1, v1, k2, v2, fluid)
    S_J = CP.PropsSI("S", k1, v1, k2, v2, fluid)
    M = CP.PropsSI("M", fluid)

    Q_raw = _safe_prop("Q", k1, v1, k2, v2, fluid)
    quality = Q_raw if (Q_raw is not None and 0.0 <= Q_raw <= 1.0) else None
    phase_str = CP.PhaseSI(k1, v1, k2, v2, fluid).replace("_", " ").title()

    Z = _safe_prop("Z", k1, v1, k2, v2, fluid)
    cp_J = _safe_prop("C", k1, v1, k2, v2, fluid)
    cv_J = _safe_prop("O", k1, v1, k2, v2, fluid)
    sound = _safe_prop("A", k1, v1, k2, v2, fluid)
    beta = _safe_prop("ISOBARIC_EXPANSION_COEFFICIENT", k1, v1, k2, v2, fluid)
    visc = _safe_prop("V", k1, v1, k2, v2, fluid)
    cond = _safe_prop("L", k1, v1, k2, v2, fluid)
    prandtl = _safe_prop("PRANDTL", k1, v1, k2, v2, fluid)
    surf_tens = _safe_prop("I", k1, v1, k2, v2, fluid) if quality is not None else None

    return FluidProperties(
        compound=fluid,
        engine="CoolProp Reference (Helmholtz EOS)",
        reference_state="CoolProp Default Datum (IIR/NBP/Triple)",
        temperature_K=T,
        pressure_bar=P_Pa / 1e5,
        phase=phase_str,
        quality=quality,
        compressibility_Z=Z,
        molar_volume_m3_mol=M / rho,
        specific_volume_m3_kg=1.0 / rho,
        density_kg_m3=rho,
        fugacity_coeff=None,
        enthalpy_kJ_kg=H_J / 1e3,
        internal_energy_kJ_kg=U_J / 1e3,
        entropy_kJ_kgK=S_J / 1e3,
        helmholtz_kJ_kg=(U_J - T * S_J) / 1e3,
        gibbs_kJ_kg=(H_J - T * S_J) / 1e3,
        cp_kJ_kgK=(cp_J / 1e3) if cp_J else None,
        cv_kJ_kgK=(cv_J / 1e3) if cv_J else None,
        sound_speed_m_s=sound,
        thermal_expansion_1_K=beta,
        viscosity_Pa_s=visc,
        thermal_conductivity_W_mK=cond,
        prandtl=prandtl,
        surface_tension_N_m=surf_tens,
    )