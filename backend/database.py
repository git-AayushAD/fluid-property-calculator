"""Lightweight JSON compound database loader for serverless deployment."""

import json
from pathlib import Path
from typing import Dict, List

DEFAULT_DATA_PATH = Path(__file__).resolve().parent / "data" / "compounds.json"


class CompoundDatabase:
    def __init__(self, file_path: Path | str = DEFAULT_DATA_PATH):
        self.file_path = Path(file_path)
        if not self.file_path.exists():
            raise FileNotFoundError(f"Database file not found: {self.file_path}")
        with open(self.file_path, "r", encoding="utf-8") as f:
            self._data: Dict[str, Dict] = json.load(f)

    def list_compounds(self) -> List[str]:
        return sorted(self._data.keys())

    def get_compound(self, name: str) -> Dict:
        key = name.strip().upper()
        if key not in self._data:
            raise KeyError(f"Compound '{name}' not found.")
        entry = dict(self._data[key])
        entry["cp_coeffs"] = tuple(entry["cp_coeffs"])
        return entry