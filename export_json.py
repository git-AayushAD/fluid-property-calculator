"""One-time script to convert compound_values.xlsx into lightweight backend/data/compounds.json."""

import json
from pathlib import Path
import pandas as pd

INPUT_XLSX = Path(r"D:\Chemical Engineering\project fluid calculator\data\compound_values.xlsx")
OUTPUT_JSON = Path(__file__).resolve().parent / "backend" / "data" / "compounds.json"
R_UNIVERSAL = 8.314462618


def safe_float(val):
    return float(val) if pd.notna(val) else None


def main() -> None:
    df = pd.read_excel(INPUT_XLSX)
    df.columns = [str(c).strip() for c in df.columns]

    records = {}
    for _, row in df.iterrows():
        name = str(row["COMPOUNDNAME"]).strip().upper()
        mol_wt = float(row["MOLWT"])
        vc = safe_float(row["VC"]) if "VC" in row.index else None
        tbp_c = safe_float(row["TBP Centi"]) if "TBP Centi" in row.index else None

        records[name] = {
            "name": name,
            "formula": str(row["FORMULA"]).strip() if "FORMULA" in row.index and pd.notna(row["FORMULA"]) else None,
            "Tc": float(row["TC Kelvin"]),
            "Pc_bar": float(row["PC Bars"]),
            "Vc_cm3_mol": vc,
            "critical_density_kg_m3": round(mol_wt * 1e3 / vc, 3) if vc and vc > 0 else None,
            "nbp_K": round(tbp_c + 273.15, 2) if tbp_c is not None else None,
            "mol_wt": mol_wt,
            "R_specific_kJ_kgK": round(R_UNIVERSAL / mol_wt, 6),
            "omega": safe_float(row["OMEGA"]),
            "cp_coeffs": [
                float(row["CPVAPA"]),
                float(row["CPVAPB"]),
                float(row["CPVAPC"]),
                float(row["CPVAPD"]),
            ],
        }

    OUTPUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUTPUT_JSON, "w", encoding="utf-8") as f:
        json.dump(records, f, indent=2)

    print(f"Exported {len(records)} compounds to {OUTPUT_JSON}")


if __name__ == "__main__":
    main()