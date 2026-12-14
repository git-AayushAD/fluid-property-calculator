"""Custom Peng-Robinson Equation of State (PR-EOS) multi-input property engine."""

from dataclasses import dataclass
import math
from typing import Dict, List, Optional, Tuple
import numpy as np
from scipy.optimize import brentq, root

R = 8.314462618          # Universal gas constant, J/(mol·K)
T_REF = 298.15           # Reference temperature, K
P_REF_BAR = 1.0          # Reference pressure, bar
SQRT2 = math.sqrt(2.0)


@dataclass
class FluidProperties:
    compound: str
    engine: str
    reference_state: str
    temperature_K: float
    pressure_bar: float
    phase: str
    quality: Optional[float]
    compressibility_Z: Optional[float]
    molar_volume_m3_mol: float
    specific_volume_m3_kg: float
    density_kg_m3: float
    fugacity_coeff: Optional[float]
    enthalpy_kJ_kg: float
    internal_energy_kJ_kg: float
    entropy_kJ_kgK: float
    helmholtz_kJ_kg: float
    gibbs_kJ_kg: float
    cp_kJ_kgK: Optional[float]
    cv_kJ_kgK: Optional[float]
    sound_speed_m_s: Optional[float]
    thermal_expansion_1_K: Optional[float]
    enthalpy_J_mol: Optional[float] = None
    enthalpy_dep_J_mol: Optional[float] = None
    entropy_J_molK: Optional[float] = None
    entropy_dep_J_molK: Optional[float] = None
    viscosity_Pa_s: Optional[float] = None
    thermal_conductivity_W_mK: Optional[float] = None
    prandtl: Optional[float] = None
    surface_tension_N_m: Optional[float] = None


def _pr_kappa(omega: float) -> float:
    if omega <= 0.491:
        return 0.37464 + 1.54226 * omega - 0.26992 * (omega ** 2)
    return 0.379642 + 1.48503 * omega - 0.164423 * (omega ** 2) + 0.016666 * (omega ** 3)


def _pr_params(T: float, Tc: float, Pc_Pa: float, omega: float) -> Tuple[float, float, float, float]:
    Tr = T / Tc
    kappa = _pr_kappa(omega)
    sqrt_alpha = 1.0 + kappa * (1.0 - math.sqrt(Tr))
    alpha = sqrt_alpha ** 2
    a_c = 0.457235529 * (R ** 2) * (Tc ** 2) / Pc_Pa
    a = a_c * alpha
    b = 0.077796074 * R * Tc / Pc_Pa
    da_dT = -(a_c * kappa * sqrt_alpha) / math.sqrt(T * Tc)
    d2a_dT2 = (a_c * kappa * (1.0 + kappa)) / (2.0 * T * math.sqrt(T * Tc))
    return a, b, da_dT, d2a_dT2


def _pr_roots(T: float, P_Pa: float, Tc: float, Pc_Pa: float, omega: float) -> Tuple[List[float], float, float]:
    a, b, _, _ = _pr_params(T, Tc, Pc_Pa, omega)
    A = a * P_Pa / ((R * T) ** 2)
    B = b * P_Pa / (R * T)
    coeffs = [1.0, B - 1.0, A - 2.0 * B - 3.0 * (B ** 2), (B ** 3) + (B ** 2) - A * B]
    roots = np.roots(coeffs)
    valid = sorted(float(r.real) for r in roots if abs(r.imag) < 1e-8 and r.real > B)
    return valid, A, B


def _ln_phi(Z: float, A: float, B: float) -> float:
    term = (Z + (1.0 + SQRT2) * B) / (Z + (1.0 - SQRT2) * B)
    return (Z - 1.0) - math.log(Z - B) - (A / (2.0 * SQRT2 * B)) * math.log(term)


def saturation_pressure(compound_data: Dict, T: float) -> float:
    """Compute PR-EOS saturation pressure (bar) at temperature T < Tc."""
    Tc = compound_data["Tc"]
    Pc_Pa = compound_data["Pc_bar"] * 1e5
    omega = compound_data["omega"]
    if T <= 0 or T >= Tc * (1.0 - 1e-6):
        raise ValueError(f"Saturation requires 0 < T < Tc ({Tc:.2f} K).")

    # Successive substitution seeded by Wilson's correlation
    P = Pc_Pa * math.exp(5.373 * (1.0 + omega) * (1.0 - Tc / T))
    P = max(1e-3, min(P, Pc_Pa * 0.9999))
    for _ in range(100):
        roots, A, B = _pr_roots(T, P, Tc, Pc_Pa, omega)
        if len(roots) < 2:
            break
        diff = _ln_phi(roots[0], A, B) - _ln_phi(roots[-1], A, B)
        if abs(diff) < 1e-11:
            return P / 1e5
        P = min(max(P * math.exp(max(-5.0, min(5.0, diff))), 1e-6), Pc_Pa * 0.99999)

    # Quartic spinodal bracket + Brent fallback for guaranteed convergence
    a, b, _, _ = _pr_params(T, Tc, Pc_Pa, omega)
    c_val = 2.0 * a / (b * R * T)
    q = [1.0, 4.0 - c_val, 2.0 + c_val, -4.0 + c_val, 1.0 - c_val]
    u_roots = sorted(float(x.real) for x in np.roots(q) if abs(x.imag) < 1e-7 and x.real > 1.0)
    if len(u_roots) >= 2:
        p_of_v = lambda v: R * T / (v - b) - a / (v ** 2 + 2.0 * b * v - b ** 2)
        p_low = max(1e-6, p_of_v(u_roots[0] * b))
        p_high = min(Pc_Pa * 0.999999, p_of_v(u_roots[-1] * b))
        p_lo = p_low + 1e-6 * (p_high - p_low)
        p_hi = p_high - 1e-6 * (p_high - p_low)

        def fug_diff(p_val: float) -> float:
            rts, A_, B_ = _pr_roots(T, p_val, Tc, Pc_Pa, omega)
            return _ln_phi(rts[0], A_, B_) - _ln_phi(rts[-1], A_, B_)

        return brentq(fug_diff, p_lo, p_hi, xtol=1e-9, rtol=1e-9) / 1e5

    raise ValueError(f"Could not converge saturation pressure at T = {T:.2f} K.")


def saturation_temperature(compound_data: Dict, P_bar: float) -> float:
    """Compute PR-EOS saturation temperature (K) at pressure P < Pc."""
    Tc = compound_data["Tc"]
    Pc_bar = compound_data["Pc_bar"]
    if P_bar <= 0 or P_bar >= Pc_bar * (1.0 - 1e-6):
        raise ValueError(f"Saturation requires 0 < P < Pc ({Pc_bar:.3f} bar).")

    T_low = max(0.25 * Tc, 20.0)
    T_high = Tc * (1.0 - 1e-5)
    while saturation_pressure(compound_data, T_low) > P_bar and T_low > 5.0:
        T_low *= 0.7
    return brentq(lambda t: saturation_pressure(compound_data, t) - P_bar, T_low, T_high, xtol=1e-7)


def _ideal_gas_props(T: float, P_bar: float, cp_coeffs: Tuple[float, float, float, float]) -> Tuple[float, float, float]:
    cA, cB, cC, cD = cp_coeffs
    cp_ig = cA + cB * T + cC * (T ** 2) + cD * (T ** 3)
    dH_ig = (
        cA * (T - T_REF)
        + 0.5 * cB * (T ** 2 - T_REF ** 2)
        + (cC / 3.0) * (T ** 3 - T_REF ** 3)
        + 0.25 * cD * (T ** 4 - T_REF ** 4)
    )
    dS_ig = (
        cA * math.log(T / T_REF)
        + cB * (T - T_REF)
        + 0.5 * cC * (T ** 2 - T_REF ** 2)
        + (cD / 3.0) * (T ** 3 - T_REF ** 3)
        - R * math.log(P_bar / P_REF_BAR)
    )
    return cp_ig, dH_ig, dS_ig


def _state_from_T_P_Z(
    compound_data: Dict,
    T: float,
    P_bar: float,
    Z: float,
    phase: str,
    quality: Optional[float] = None,
) -> FluidProperties:
    Tc = compound_data["Tc"]
    Pc_Pa = compound_data["Pc_bar"] * 1e5
    omega = compound_data["omega"]
    M = compound_data["mol_wt"] * 1e-3  # kg/mol
    P_Pa = P_bar * 1e5

    a, b, da_dT, d2a_dT2 = _pr_params(T, Tc, Pc_Pa, omega)
    A = a * P_Pa / ((R * T) ** 2)
    B = b * P_Pa / (R * T)
    v = Z * R * T / P_Pa
    D = (v ** 2) + 2.0 * b * v - (b ** 2)

    ln_phi_val = _ln_phi(Z, A, B)
    lam = math.log((v + (1.0 + SQRT2) * b) / (v + (1.0 - SQRT2) * b))

    H_dep = R * T * (Z - 1.0) + ((T * da_dT - a) / (2.0 * SQRT2 * b)) * lam
    S_dep = R * math.log(Z - B) + (da_dT / (2.0 * SQRT2 * b)) * lam
    Cv_dep = (T * d2a_dT2 / (2.0 * SQRT2 * b)) * lam

    cp_ig, H_ig, S_ig = _ideal_gas_props(T, P_bar, compound_data["cp_coeffs"])
    H = H_ig + H_dep
    S = S_ig + S_dep
    U = H - P_Pa * v
    A_helm = U - T * S
    G_gibbs = H - T * S

    dP_dT = R / (v - b) - da_dT / D
    dP_dv = -R * T / ((v - b) ** 2) + 2.0 * a * (v + b) / (D ** 2)

    Cv = (cp_ig - R) + Cv_dep
    if dP_dv < 0 and Cv > 0:
        Cp = Cv - T * (dP_dT ** 2) / dP_dv
        beta = -(1.0 / v) * (dP_dT / dP_dv)
        c_sq = -((v ** 2) / M) * (Cp / Cv) * dP_dv
        sound_speed = math.sqrt(c_sq) if c_sq > 0 else None
    else:
        Cp, beta, sound_speed = None, None, None

    return FluidProperties(
        compound=compound_data["name"],
        engine="Custom Peng-Robinson EOS",
        reference_state="Ideal Gas @ 298.15 K, 1 bar",
        temperature_K=T,
        pressure_bar=P_bar,
        phase=phase,
        quality=quality,
        compressibility_Z=Z,
        molar_volume_m3_mol=v,
        specific_volume_m3_kg=v / M,
        density_kg_m3=M / v,
        fugacity_coeff=math.exp(ln_phi_val),
        enthalpy_kJ_kg=(H / M) / 1e3,
        internal_energy_kJ_kg=(U / M) / 1e3,
        entropy_kJ_kgK=(S / M) / 1e3,
        helmholtz_kJ_kg=(A_helm / M) / 1e3,
        gibbs_kJ_kg=(G_gibbs / M) / 1e3,
        cp_kJ_kgK=(Cp / M) / 1e3 if Cp is not None else None,
        cv_kJ_kgK=(Cv / M) / 1e3 if Cv is not None else None,
        sound_speed_m_s=sound_speed,
        thermal_expansion_1_K=beta,
        enthalpy_J_mol=H,
        enthalpy_dep_J_mol=H_dep,
        entropy_J_molK=S,
        entropy_dep_J_molK=S_dep,
    )


def calculate_TP(
    compound_data: Dict,
    T: float,
    P_bar: float,
    force_phase: Optional[str] = None,
) -> FluidProperties:
    """Direct (T, P) Peng-Robinson EOS evaluation."""
    if T <= 0 or P_bar <= 0:
        raise ValueError("Temperature (K) and Pressure (bar) must be strictly positive.")

    Tc = compound_data["Tc"]
    Pc_bar = compound_data["Pc_bar"]
    omega = compound_data["omega"]
    roots, A, B = _pr_roots(T, P_bar * 1e5, Tc, Pc_bar * 1e5, omega)

    if not roots:
        raise ValueError("No physically valid compressibility root (Z > B) found.")

    if len(roots) == 1:
        z = roots[0]
        if T > Tc and P_bar > Pc_bar:
            phase = "Supercritical Fluid"
        elif T > Tc:
            phase = "Supercritical Gas"
        elif P_bar > Pc_bar:
            phase = "Compressed Liquid"
        else:
            phase = "Liquid" if z < 0.3 else "Vapour"
        return _state_from_T_P_Z(compound_data, T, P_bar, z, phase)

    zL, zV = roots[0], roots[-1]
    if force_phase == "Liquid":
        return _state_from_T_P_Z(compound_data, T, P_bar, zL, "Saturated Liquid", quality=0.0)
    if force_phase == "Vapour":
        return _state_from_T_P_Z(compound_data, T, P_bar, zV, "Saturated Vapour", quality=1.0)

    if _ln_phi(zL, A, B) < _ln_phi(zV, A, B):
        return _state_from_T_P_Z(compound_data, T, P_bar, zL, "Liquid")
    return _state_from_T_P_Z(compound_data, T, P_bar, zV, "Vapour")


def _blend_two_phase(liq: FluidProperties, vap: FluidProperties, Q: float) -> FluidProperties:
    if not (0.0 <= Q <= 1.0):
        raise ValueError("Quality must be between 0.0 and 1.0.")
    if Q <= 1e-9:
        return liq
    if Q >= 1.0 - 1e-9:
        return vap

    M = liq.molar_volume_m3_mol / liq.specific_volume_m3_kg
    v_mix = (1.0 - Q) * liq.molar_volume_m3_mol + Q * vap.molar_volume_m3_mol
    Z_mix = (1.0 - Q) * liq.compressibility_Z + Q * vap.compressibility_Z
    H_mol = (1.0 - Q) * liq.enthalpy_J_mol + Q * vap.enthalpy_J_mol
    H_dep = (1.0 - Q) * liq.enthalpy_dep_J_mol + Q * vap.enthalpy_dep_J_mol
    S_mol = (1.0 - Q) * liq.entropy_J_molK + Q * vap.entropy_J_molK
    S_dep = (1.0 - Q) * liq.entropy_dep_J_molK + Q * vap.entropy_dep_J_molK

    return FluidProperties(
        compound=liq.compound,
        engine="Custom Peng-Robinson EOS",
        reference_state=liq.reference_state,
        temperature_K=liq.temperature_K,
        pressure_bar=liq.pressure_bar,
        phase="Two-Phase (VLE)",
        quality=Q,
        compressibility_Z=Z_mix,
        molar_volume_m3_mol=v_mix,
        specific_volume_m3_kg=v_mix / M,
        density_kg_m3=M / v_mix,
        fugacity_coeff=liq.fugacity_coeff,
        enthalpy_kJ_kg=(H_mol / M) / 1e3,
        internal_energy_kJ_kg=(1.0 - Q) * liq.internal_energy_kJ_kg + Q * vap.internal_energy_kJ_kg,
        entropy_kJ_kgK=(S_mol / M) / 1e3,
        helmholtz_kJ_kg=(1.0 - Q) * liq.helmholtz_kJ_kg + Q * vap.helmholtz_kJ_kg,
        gibbs_kJ_kg=(1.0 - Q) * liq.gibbs_kJ_kg + Q * vap.gibbs_kJ_kg,
        cp_kJ_kgK=None,
        cv_kJ_kgK=None,
        sound_speed_m_s=None,
        thermal_expansion_1_K=None,
        enthalpy_J_mol=H_mol,
        enthalpy_dep_J_mol=H_dep,
        entropy_J_molK=S_mol,
        entropy_dep_J_molK=S_dep,
    )


def _calculate_TQ(compound_data: Dict, T: float, Q: float) -> FluidProperties:
    P_sat = saturation_pressure(compound_data, T)
    liq = calculate_TP(compound_data, T, P_sat, force_phase="Liquid")
    vap = calculate_TP(compound_data, T, P_sat, force_phase="Vapour")
    return _blend_two_phase(liq, vap, Q)


def _calculate_PQ(compound_data: Dict, P_bar: float, Q: float) -> FluidProperties:
    T_sat = saturation_temperature(compound_data, P_bar)
    liq = calculate_TP(compound_data, T_sat, P_bar, force_phase="Liquid")
    vap = calculate_TP(compound_data, T_sat, P_bar, force_phase="Vapour")
    return _blend_two_phase(liq, vap, Q)


def _calculate_T_rho(compound_data: Dict, T: float, rho: float) -> FluidProperties:
    if T <= 0 or rho <= 0:
        raise ValueError("Temperature (K) and Density (kg/m³) must be positive.")
    Tc = compound_data["Tc"]
    Pc_Pa = compound_data["Pc_bar"] * 1e5
    omega = compound_data["omega"]
    M = compound_data["mol_wt"] * 1e-3
    v = M / rho
    a, b, _, _ = _pr_params(T, Tc, Pc_Pa, omega)
    if v <= b:
        raise ValueError(f"Density exceeds PR-EOS packing limit ({M / b:.2f} kg/m³).")

    if T < Tc * (1.0 - 1e-6):
        P_sat = saturation_pressure(compound_data, T)
        liq = calculate_TP(compound_data, T, P_sat, force_phase="Liquid")
        vap = calculate_TP(compound_data, T, P_sat, force_phase="Vapour")
        if vap.density_kg_m3 <= rho <= liq.density_kg_m3:
            Q = (v - liq.molar_volume_m3_mol) / (vap.molar_volume_m3_mol - liq.molar_volume_m3_mol)
            return _blend_two_phase(liq, vap, Q)

    P_Pa = R * T / (v - b) - a / ((v ** 2) + 2.0 * b * v - (b ** 2))
    if P_Pa <= 0:
        raise ValueError("Specified (T, Density) falls in a mechanically unstable state.")
    P_bar = P_Pa / 1e5
    Z = P_Pa * v / (R * T)
    phase = "Supercritical Fluid" if (T > Tc and P_bar > compound_data["Pc_bar"]) else ("Liquid" if Z < 0.3 else "Vapour")
    return _state_from_T_P_Z(compound_data, T, P_bar, Z, phase)


def _calculate_P_prop(compound_data: Dict, P_bar: float, prop: str, target: float) -> FluidProperties:
    Tc = compound_data["Tc"]
    Pc_bar = compound_data["Pc_bar"]
    getter = {
        "H": lambda p: p.enthalpy_kJ_kg,
        "S": lambda p: p.entropy_kJ_kgK,
        "U": lambda p: p.internal_energy_kJ_kg,
        "D": lambda p: p.density_kg_m3,
    }[prop]

    T_min, T_max = max(30.0, 0.25 * Tc), max(2000.0, 4.0 * Tc)

    if P_bar < Pc_bar * (1.0 - 1e-5):
        T_sat = saturation_temperature(compound_data, P_bar)
        liq = calculate_TP(compound_data, T_sat, P_bar, force_phase="Liquid")
        vap = calculate_TP(compound_data, T_sat, P_bar, force_phase="Vapour")
        vL, vV = getter(liq), getter(vap)
        if prop == "D":
            if vV <= target <= vL:
                M = liq.molar_volume_m3_mol / liq.specific_volume_m3_kg
                Q = (M / target - liq.molar_volume_m3_mol) / (vap.molar_volume_m3_mol - liq.molar_volume_m3_mol)
                return _blend_two_phase(liq, vap, Q)
            lo, hi = (T_min, T_sat - 1e-4) if target > vL else (T_sat + 1e-4, T_max)
        else:
            if vL <= target <= vV:
                Q = (target - vL) / (vV - vL)
                return _blend_two_phase(liq, vap, Q)
            lo, hi = (T_min, T_sat - 1e-4) if target < vL else (T_sat + 1e-4, T_max)
    else:
        lo, hi = T_min, T_max

    T_sol = brentq(lambda t: getter(calculate_TP(compound_data, t, P_bar)) - target, lo, hi, xtol=1e-6)
    return calculate_TP(compound_data, T_sol, P_bar)


def _calculate_T_prop(compound_data: Dict, T: float, prop: str, target: float) -> FluidProperties:
    Tc = compound_data["Tc"]
    Pc_bar = compound_data["Pc_bar"]
    getter = {
        "H": lambda p: p.enthalpy_kJ_kg,
        "S": lambda p: p.entropy_kJ_kgK,
        "U": lambda p: p.internal_energy_kJ_kg,
    }[prop]

    P_min, P_max = 1e-4, max(1000.0, 15.0 * Pc_bar)

    if T < Tc * (1.0 - 1e-5):
        P_sat = saturation_pressure(compound_data, T)
        liq = calculate_TP(compound_data, T, P_sat, force_phase="Liquid")
        vap = calculate_TP(compound_data, T, P_sat, force_phase="Vapour")
        vL, vV = getter(liq), getter(vap)
        if min(vL, vV) <= target <= max(vL, vV):
            Q = (target - vL) / (vV - vL)
            return _blend_two_phase(liq, vap, Q)
        brackets = [(P_min, P_sat * (1.0 - 1e-5)), (P_sat * (1.0 + 1e-5), P_max)]
    else:
        brackets = [(P_min, P_max)]

    err = lambda lp: getter(calculate_TP(compound_data, T, math.exp(lp))) - target
    for lo, hi in brackets:
        grid = np.linspace(math.log(lo), math.log(hi), 30)
        vals = [err(lp) for lp in grid]
        for i in range(len(grid) - 1):
            if vals[i] * vals[i + 1] <= 0:
                lp_sol = brentq(err, grid[i], grid[i + 1], xtol=1e-7)
                return calculate_TP(compound_data, T, math.exp(lp_sol))

    raise ValueError(f"No valid pressure found for T={T:.2f} K and {prop}={target:.3f}.")


def _calculate_HS(compound_data: Dict, H_target: float, S_target: float) -> FluidProperties:
    Tc = compound_data["Tc"]
    Pc_bar = compound_data["Pc_bar"]

    # Check inside two-phase dome first
    t_grid = np.linspace(max(40.0, 0.35 * Tc), Tc * (1.0 - 1e-4), 25)

    def dome_err(T_val: float) -> float:
        P_sat = saturation_pressure(compound_data, T_val)
        liq = calculate_TP(compound_data, T_val, P_sat, force_phase="Liquid")
        vap = calculate_TP(compound_data, T_val, P_sat, force_phase="Vapour")
        qH = (H_target - liq.enthalpy_kJ_kg) / (vap.enthalpy_kJ_kg - liq.enthalpy_kJ_kg)
        qS = (S_target - liq.entropy_kJ_kgK) / (vap.entropy_kJ_kgK - liq.entropy_kJ_kgK)
        return qH - qS

    d_vals = []
    for tg in t_grid:
        try:
            d_vals.append(dome_err(float(tg)))
        except Exception:
            d_vals.append(float("nan"))

    for i in range(len(t_grid) - 1):
        if math.isfinite(d_vals[i]) and math.isfinite(d_vals[i + 1]) and d_vals[i] * d_vals[i + 1] <= 0:
            T_sol = brentq(dome_err, float(t_grid[i]), float(t_grid[i + 1]), xtol=1e-6)
            P_sat = saturation_pressure(compound_data, T_sol)
            liq = calculate_TP(compound_data, T_sol, P_sat, force_phase="Liquid")
            vap = calculate_TP(compound_data, T_sol, P_sat, force_phase="Vapour")
            Q = (H_target - liq.enthalpy_kJ_kg) / (vap.enthalpy_kJ_kg - liq.enthalpy_kJ_kg)
            if 0.0 <= Q <= 1.0:
                return _blend_two_phase(liq, vap, Q)

    # Single-phase 2D solver on (T, ln P)
    def res(x: np.ndarray) -> List[float]:
        T_val, logP = float(x[0]), float(x[1])
        if T_val <= 20.0 or logP < -10.0 or logP > 10.0:
            return [1e6, 1e6]
        try:
            p = calculate_TP(compound_data, T_val, math.exp(logP))
            return [p.enthalpy_kJ_kg - H_target, (p.entropy_kJ_kgK - S_target) * 100.0]
        except Exception:
            return [1e6, 1e6]

    for guess in ([1.15 * Tc, math.log(1.1 * Pc_bar)], [1.3 * Tc, math.log(0.2 * Pc_bar)], [0.8 * Tc, math.log(1.5 * Pc_bar)]):
        sol = root(res, guess, method="hybr", tol=1e-9)
        if sol.success and np.linalg.norm(sol.fun) < 1e-4:
            return calculate_TP(compound_data, float(sol.x[0]), math.exp(float(sol.x[1])))

    raise ValueError("Could not converge (H, S) flash for these inputs.")


def solve_state(
    compound_data: Dict,
    key1: str,
    val1: float,
    key2: str,
    val2: float,
) -> FluidProperties:
    """
    Universal PR-EOS state solver accepting any supported pair from:
    'T' (K), 'P' (bar), 'D' (kg/m³), 'Q' (0-1), 'H' (kJ/kg), 'S' (kJ/(kg·K)), 'U' (kJ/kg).
    """
    if key1 == key2:
        raise ValueError("Select two different thermodynamic properties.")

    inputs = {key1: float(val1), key2: float(val2)}
    keys = frozenset(inputs.keys())

    if keys == {"T", "P"}:
        return calculate_TP(compound_data, inputs["T"], inputs["P"])
    if keys == {"T", "Q"}:
        return _calculate_TQ(compound_data, inputs["T"], inputs["Q"])
    if keys == {"P", "Q"}:
        return _calculate_PQ(compound_data, inputs["P"], inputs["Q"])
    if keys == {"T", "D"}:
        return _calculate_T_rho(compound_data, inputs["T"], inputs["D"])
    if "P" in keys:
        other = next(k for k in keys if k != "P")
        return _calculate_P_prop(compound_data, inputs["P"], other, inputs[other])
    if "T" in keys:
        other = next(k for k in keys if k != "T")
        return _calculate_T_prop(compound_data, inputs["T"], other, inputs[other])
    if keys == {"H", "S"}:
        return _calculate_HS(compound_data, inputs["H"], inputs["S"])

    raise NotImplementedError(
        f"Custom PR-EOS flash for pair ({key1}, {key2}) is not implemented. "
        "Switch to CoolProp Reference mode or pair with T, P, or (H, S)."
    )


def generate_phase_envelope(compound_data: Dict, n_points: int = 35) -> Dict[str, List[float]]:
    """Compute saturated liquid and vapour curves for T-s and P-v diagrams."""
    Tc = compound_data["Tc"]
    T_vals = np.linspace(max(0.55 * Tc, 60.0), Tc * 0.992, n_points)
    env = {"T": [], "P": [], "vL": [], "vV": [], "sL": [], "sV": []}
    for T in T_vals:
        try:
            P_sat = saturation_pressure(compound_data, float(T))
            liq = calculate_TP(compound_data, float(T), P_sat, force_phase="Liquid")
            vap = calculate_TP(compound_data, float(T), P_sat, force_phase="Vapour")
            env["T"].append(float(T))
            env["P"].append(P_sat)
            env["vL"].append(liq.specific_volume_m3_kg)
            env["vV"].append(vap.specific_volume_m3_kg)
            env["sL"].append(liq.entropy_kJ_kgK)
            env["sV"].append(vap.entropy_kJ_kgK)
        except Exception:
            continue
    return env