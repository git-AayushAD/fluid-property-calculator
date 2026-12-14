# Thermodynamic Fluid Property Calculator

A dual-engine web application for calculating real-fluid thermodynamic and transport properties from any two independent intensive state variables.

- **Frontend:** HTML, CSS, JavaScript, Plotly.js (hosted on GitHub Pages)
- **Backend:** FastAPI + NumPy + SciPy + CoolProp (hosted on Vercel)

## Features
- **Custom Peng-Robinson EOS (`backend/calculator.py`):** 469 pure components, multi-input flash solvers `(T, P)`, `(T, ρ)`, `(P, ρ)`, `(T, Q)`, `(P, Q)`, `(P, H)`, `(P, S)`, `(P, U)`, `(T, H)`, `(T, S)`, `(T, U)`, and `(H, S)`, VLE saturation solver, analytical $C_p/C_v/$sound speed/thermal expansion derivatives, and interactive $T\text{–}s$ & $P\text{–}v$ phase domes.
- **Reference Helmholtz EOS (`backend/reference_engine.py`):** CoolProp integration for % deviation benchmarking and transport properties (viscosity, thermal conductivity, Prandtl number, surface tension).

## Local Setup
```bash
# Backend
cd backend
python -m pip install -r requirements.txt
python -m uvicorn main:app --reload

# Frontend (in a second terminal)
cd docs
python -m http.server 5500