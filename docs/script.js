// Replace with your live Vercel URL after deploying (no trailing slash)
const API_BASE_URL = "https://fluid-property-calculator.vercel.app";

const DEFAULTS = { T: 350, P: 80, D: 150, Q: 0.5, H: 0, S: 0, U: 0 };

const el = (id) => document.getElementById(id);

function fmt(val, digits = 4, unit = "") {
  if (val === null || val === undefined || Number.isNaN(val)) return "—";
  const str = Math.abs(val) > 0 && (Math.abs(val) < 1e-3 || Math.abs(val) >= 1e6)
    ? val.toExponential(3)
    : Number(val).toFixed(digits);
  return unit ? `${str} ${unit}` : str;
}

function pctDiff(prVal, refVal) {
  if (prVal == null || refVal == null || Math.abs(refVal) < 1e-12) return "—";
  const err = (100 * (prVal - refVal)) / Math.abs(refVal);
  return `${err >= 0 ? "+" : ""}${err.toFixed(2)}%`;
}

function showStatus(msg, type = "warn") {
  const box = el("status-box");
  box.textContent = msg;
  box.className = `status ${type}`;
}

function clearStatus() {
  el("status-box").className = "status hidden";
}

async function loadCompounds() {
  try {
    const res = await fetch(`${API_BASE_URL}/api/compounds`);
    if (!res.ok) throw new Error("Failed to load compound list.");
    const data = await res.json();
    const select = el("compound-select");
    select.innerHTML = data.compounds
      .map((c) => `<option value="${c}" ${c === "CARBON DIOXIDE" ? "selected" : ""}>${c}</option>`)
      .join("");
    await loadConstants(select.value);
  } catch (err) {
    showStatus(`Cannot reach API at ${API_BASE_URL}. Make sure your backend is running.`, "error");
  }
}

async function loadConstants(name) {
  el("const-title").textContent = `Pure-Component Constants: ${name}`;
  const res = await fetch(`${API_BASE_URL}/api/constants/${encodeURIComponent(name)}`);
  if (!res.ok) return;
  const c = await res.json();

  const rows = [
    ["Formula", c.formula || "—"],
    ["Molar Weight", fmt(c.mol_wt, 4, "g/mol")],
    ["Specific Gas Constant (R)", fmt(c.R_specific_kJ_kgK, 4, "kJ/(kg·K)")],
    ["Critical Temperature (Tc)", fmt(c.Tc, 2, "K")],
    ["Critical Pressure (Pc)", fmt(c.Pc_bar, 3, "bar")],
    ["Critical Density (ρc)", fmt(c.critical_density_kg_m3, 2, "kg/m³")],
    ["Acentric Factor (ω)", fmt(c.omega, 4)],
    ["Normal Boiling Point", fmt(c.nbp_K, 2, "K")],
    ["Triple Point Temperature", fmt(c.triple_point_K, 2, "K")],
    ["Gas Dipole Moment", fmt(c.dipole_moment_Cm, 3, "C·m")],
    ["CoolProp Reference Support", c.has_coolprop ? `Available (${c.coolprop_name})` : "PR-EOS Only"],
  ];

  el("constants-body").innerHTML = rows
    .map(([k, v]) => `<tr><td>${k}</td><td><strong>${v}</strong></td></tr>`)
    .join("");
}

function renderTable(pr, ref) {
  const rows = [
    ["Phase", pr?.phase ?? "—", ref?.phase ?? "—", "—"],
    ["Temperature (K)", fmt(pr?.temperature_K, 2), fmt(ref?.temperature_K, 2), pctDiff(pr?.temperature_K, ref?.temperature_K)],
    ["Pressure (bar)", fmt(pr?.pressure_bar, 4), fmt(ref?.pressure_bar, 4), pctDiff(pr?.pressure_bar, ref?.pressure_bar)],
    ["Density (kg/m³)", fmt(pr?.density_kg_m3, 4), fmt(ref?.density_kg_m3, 4), pctDiff(pr?.density_kg_m3, ref?.density_kg_m3)],
    ["Specific Volume (m³/kg)", fmt(pr?.specific_volume_m3_kg, 6), fmt(ref?.specific_volume_m3_kg, 6), pctDiff(pr?.specific_volume_m3_kg, ref?.specific_volume_m3_kg)],
    ["Compressibility Factor (Z)", fmt(pr?.compressibility_Z, 5), fmt(ref?.compressibility_Z, 5), pctDiff(pr?.compressibility_Z, ref?.compressibility_Z)],
    ["Quality (x)", fmt(pr?.quality, 4), fmt(ref?.quality, 4), "—"],
    ["Isobaric Cp (kJ/(kg·K))", fmt(pr?.cp_kJ_kgK, 4), fmt(ref?.cp_kJ_kgK, 4), pctDiff(pr?.cp_kJ_kgK, ref?.cp_kJ_kgK)],
    ["Isochoric Cv (kJ/(kg·K))", fmt(pr?.cv_kJ_kgK, 4), fmt(ref?.cv_kJ_kgK, 4), pctDiff(pr?.cv_kJ_kgK, ref?.cv_kJ_kgK)],
    ["Sound Speed (m/s)", fmt(pr?.sound_speed_m_s, 2), fmt(ref?.sound_speed_m_s, 2), pctDiff(pr?.sound_speed_m_s, ref?.sound_speed_m_s)],
    ["Thermal Expansion β (1/K)", fmt(pr?.thermal_expansion_1_K, 4), fmt(ref?.thermal_expansion_1_K, 4), pctDiff(pr?.thermal_expansion_1_K, ref?.thermal_expansion_1_K)],
    ["Fugacity Coefficient (φ)", fmt(pr?.fugacity_coeff, 5), "—", "PR-EOS"],
    ["Enthalpy H (kJ/kg)*", fmt(pr?.enthalpy_kJ_kg, 3), fmt(ref?.enthalpy_kJ_kg, 3), "Datum differs"],
    ["Internal Energy U (kJ/kg)*", fmt(pr?.internal_energy_kJ_kg, 3), fmt(ref?.internal_energy_kJ_kg, 3), "Datum differs"],
    ["Entropy S (kJ/(kg·K))*", fmt(pr?.entropy_kJ_kgK, 4), fmt(ref?.entropy_kJ_kgK, 4), "Datum differs"],
    ["Helmholtz Energy A (kJ/kg)*", fmt(pr?.helmholtz_kJ_kg, 3), fmt(ref?.helmholtz_kJ_kg, 3), "Datum differs"],
    ["Gibbs Free Energy G (kJ/kg)*", fmt(pr?.gibbs_kJ_kg, 3), fmt(ref?.gibbs_kJ_kg, 3), "Datum differs"],
    ["Dynamic Viscosity (Pa·s)", "—", fmt(ref?.viscosity_Pa_s, 4), "Transport"],
    ["Thermal Conductivity (W/(m·K))", "—", fmt(ref?.thermal_conductivity_W_mK, 5), "Transport"],
    ["Prandtl Number", "—", fmt(ref?.prandtl, 4), "Transport"],
    ["Surface Tension (N/m)", "—", fmt(ref?.surface_tension_N_m, 5), "VLE only"],
  ];

  el("results-body").innerHTML = rows
    .map(([p, v1, v2, d]) => `<tr><td>${p}</td><td>${v1}</td><td>${v2}</td><td>${d}</td></tr>`)
    .join("");
}

function renderCharts(compound, pr, env) {
  if (!pr || !env || !env.T || env.T.length === 0) {
    el("charts-card").classList.add("hidden");
    return;
  }
  el("charts-card").classList.remove("hidden");

  Plotly.newPlot("ts-chart", [
    { x: env.sL, y: env.T, mode: "lines", name: "Sat. Liquid", line: { color: "#0969da", width: 2 } },
    { x: env.sV, y: env.T, mode: "lines", name: "Sat. Vapour", line: { color: "#cf222e", width: 2 } },
    { x: [pr.entropy_kJ_kgK], y: [pr.temperature_K], mode: "markers", name: "State Point", marker: { color: "#1f2328", size: 10 } },
  ], {
    title: `${compound} — T–s Diagram`,
    xaxis: { title: "Entropy s (kJ/(kg·K))" },
    yaxis: { title: "Temperature T (K)" },
    margin: { t: 40, r: 20, b: 45, l: 55 },
  }, { responsive: true });

  Plotly.newPlot("pv-chart", [
    { x: env.vL, y: env.P, mode: "lines", name: "Sat. Liquid", line: { color: "#0969da", width: 2 } },
    { x: env.vV, y: env.P, mode: "lines", name: "Sat. Vapour", line: { color: "#cf222e", width: 2 } },
    { x: [pr.specific_volume_m3_kg], y: [pr.pressure_bar], mode: "markers", name: "State Point", marker: { color: "#1f2328", size: 10 } },
  ], {
    title: `${compound} — P–v Diagram`,
    xaxis: { title: "Specific Volume v (m³/kg)", type: "log" },
    yaxis: { title: "Pressure P (bar)", type: "log" },
    margin: { t: 40, r: 20, b: 45, l: 55 },
  }, { responsive: true });
}

async function runCalculation() {
  clearStatus();
  const btn = el("calc-btn");
  btn.disabled = true;
  btn.textContent = "Calculating...";

  try {
    const payload = {
      compound: el("compound-select").value,
      mode: el("mode-select").value,
      key1: el("key1").value,
      val1: parseFloat(el("val1").value),
      key2: el("key2").value,
      val2: parseFloat(el("val2").value),
    };

    const res = await fetch(`${API_BASE_URL}/api/calculate`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });

    const data = await res.json();
    if (!res.ok) {
      const msg = typeof data.detail === "string" ? data.detail : JSON.stringify(data.detail);
      showStatus(msg, "error");
      return;
    }

    const notes = [...(data.warnings || []), ...Object.entries(data.errors || {}).map(([k, v]) => `${k}: ${v}`)];
    if (notes.length) showStatus(notes.join(" | "), "warn");

    const primary = data.pr || data.reference;
    el("m-phase").textContent = primary.phase;
    el("m-temp").textContent = fmt(primary.temperature_K, 2, "K");
    el("m-press").textContent = fmt(primary.pressure_bar, 3, "bar");
    el("m-dens").textContent = fmt(primary.density_kg_m3, 3, "kg/m³");

    renderTable(data.pr, data.reference);
    renderCharts(payload.compound, data.pr, data.phase_envelope);
    el("results-section").classList.remove("hidden");
  } catch (err) {
    showStatus(`Request failed: ${err.message}`, "error");
  } finally {
    btn.disabled = false;
    btn.textContent = "Calculate Properties";
  }
}

document.addEventListener("DOMContentLoaded", () => {
  loadCompounds();
  el("compound-select").addEventListener("change", (e) => loadConstants(e.target.value));
  el("key1").addEventListener("change", (e) => { el("val1").value = DEFAULTS[e.target.value]; });
  el("key2").addEventListener("change", (e) => { el("val2").value = DEFAULTS[e.target.value]; });
  el("calc-btn").addEventListener("click", runCalculation);
});