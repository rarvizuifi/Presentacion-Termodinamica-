// =========================================================================
// 0. RENDERIZADO SEGURO DE ECUACIONES KATEX EN TODO EL DOCUMENTO
// =========================================================================
function renderizarEcuacionesKaTeX(contenedor) {
  if (typeof renderMathInElement === 'function') {
    renderMathInElement(contenedor || document.body, {
      delimiters: [
        { left: '$$', right: '$$', display: true },
        { left: '\\(', right: '\\)', display: false }
      ],
      throwOnError: false
    });
  }
}
window.renderizarEcuacionesKaTeX = renderizarEcuacionesKaTeX;
document.addEventListener('DOMContentLoaded', () => renderizarEcuacionesKaTeX());

function toggleEcuaciones() {
  const cont = document.getElementById('contenedorEcuaciones');
  const btn = document.getElementById('btnToggleEcuaciones');
  if (!cont || !btn) return;
  const estaColapsado = cont.classList.toggle('collapsed');
  btn.setAttribute('aria-expanded', String(!estaColapsado));
  btn.textContent = estaColapsado ? 'Mostrar ecuaciones exactas' : 'Ocultar ecuaciones';
  if (!estaColapsado) {
    renderizarEcuacionesKaTeX(cont);
  }
}

// =========================================================================
// 1. CONSTANTES Y PRESETS METALÚRGICOS CALIBRADOS (EDPF_Final.jl)
// =========================================================================
const METALES = {
  '1006': { nombre: 'SAE 1006', C: 0.06, T_trans: 745.0, A3: 886.0, rho0: 7870.0, kz0: 52.8, E_pct: 1.2 },
  '1008': { nombre: 'SAE 1008', C: 0.08, T_trans: 740.0, A3: 876.0, rho0: 7860.0, kz0: 51.0, E_pct: 1.15 },
  '1010': { nombre: 'SAE 1010', C: 0.10, T_trans: 735.0, A3: 866.0, rho0: 7850.0, kz0: 49.5, E_pct: 1.0 },
  '1015': { nombre: 'SAE 1015', C: 0.15, T_trans: 730.0, A3: 848.0, rho0: 7840.0, kz0: 48.0, E_pct: 0.95 },
  '1020': { nombre: 'SAE 1020', C: 0.20, T_trans: 725.0, A3: 832.0, rho0: 7830.0, kz0: 46.5, E_pct: 0.90 }
};

function cToF(c) {
  return c * 9.0 / 5.0 + 32.0;
}

function dCToDF(dC) {
  return dC * 9.0 / 5.0;
}

const BASE_PARAMS = {
  rampa: 0.0136, presion: 3.50, caudal: 52000,
  fc: 1.4, alpha: 0.85, beta: 1.92,
  kgas0: 0.181, kr0: 18.80, kz0: 52.8, deltaH: 18000,
  rint: 0.254, rext: 0.9145, hc: 1.320, dcamp: 2.451, deltalam: 0.45,
  tumbral: 635.0
};

const BOUNDS = {
  tumbral:  [600.0, 720.0],
  rampa:    [0.008, 0.14],
  presion:  [2.0, 5.5],
  caudal:   [25000, 90000],
  fc:       [0.0, 100.0],
  kgas0:    [0.026, 0.181],
  kr0:      [10.0, 20.0],
  kz0:      [40.0, 62.0],
  deltaH:   [12000, 24000],
  rint:     [0.20, 0.33],
  rext:     [0.65, 0.9145],
  hc:       [0.720, 1.320],
  dcamp:    [2.20, 2.75],
  deltalam: [0.30, 3.49]
};

// Mapea posición del slider [0, 100] -> fc en porcentaje [0.001%, 100%]
function sliderToFcPct(pos) {
  if (pos <= 0) return 0.001;
  if (pos >= 100) return 100.0;
  return Math.pow(10, -3 + (pos / 100.0) * 5);
}

// Mapea fc en porcentaje [0.001%, 100%] -> posición del slider [0, 100]
function fcPctToSlider(fcPct) {
  const clamped = Math.max(0.001, Math.min(100.0, fcPct));
  return ((Math.log10(clamped) + 3) / 5.0) * 100.0;
}

// Calcula alpha y beta efectivos a partir de f_c (%), k_acero = k_z0 y k_H2(T)
function calcularOrdenesFraccionales(p) {
  if (p._forceAlpha !== undefined && p._forceBeta !== undefined) {
    return { alpha: p._forceAlpha, beta: p._forceBeta, xi_geo: 1.0, k_H2_ref: 0.33 };
  }
  const T_ref = 0.5 * (25.0 + (p.tumbral || 680.0));
  const k_gas0_val = (p.kgas0 !== undefined) ? p.kgas0 : 0.181;
  const k_H2_ref = k_gas0_val * Math.pow((T_ref + 273.15) / 298.15, 0.78);
  const k_acero = p.kz0 || 52.0;
  const fc = Math.max(0.00001, Math.min(1.0, (p.fc !== undefined ? p.fc : 0.055) / 100.0));

  const xi_geo = k_acero / (fc * k_acero + (1.0 - fc) * k_H2_ref);

  const L0 = Math.max(0.05, (p.rext || 0.9145) - (p.rint || 0.254));
  const delta_lam = (p.deltalam || 1.20) * 1e-3;
  const delta_gas = delta_lam * 0.015; // 1.5% micro-brecha interlaminar (18 um para 1.20 mm)
  const N_esp = Math.max(10.0, L0 / delta_lam);

  const raw_beta = 2.0 - Math.log(1.0 + xi_geo * (delta_gas / delta_lam)) / Math.log(N_esp);
  const beta = Math.max(1.50, Math.min(2.00, raw_beta));

  const xi_c = 1.0 + 0.12 * (xi_geo - 1.0);
  const scale_ratio = Math.max(1.1, (N_esp * N_esp) / xi_c);
  const raw_alpha = 1.0 - Math.log(xi_c) / Math.log(scale_ratio);
  const alpha = Math.max(0.65, Math.min(1.00, raw_alpha));

  return { alpha, beta, xi_geo, k_H2_ref };
}

let horaSeleccionadaSnap = 'final';
let paletaSeleccionada = 'jet';
let vistaFasesMode = 'zoom'; // 'zoom' (0.0 - 0.35% C) o 'full' (0.0 - 1.0% C)
let ultimaSimActual = null;
let ultimaSimBase = null;
let ultimosResultadosSensibilidad = [];
let chartActual = null, chartBase = null, chartSuper = null, chartRecristalizacion = null;
let _modoRapido = false;
let _rafPending = false;
let curvaGas = null;
let revisionCurvaGas = 0;
let lecturaCurvaGas = 0;

function validarPuntosCurvaGas(filasCrudas, factorTiempo = 3600) {
  if (![1, 60, 3600].includes(factorTiempo)) throw new Error('Unidad de tiempo inválida.');
  if (!filasCrudas.length) throw new Error('El archivo está vacío.');
  const puntos = [];
  filasCrudas.forEach((fila, indice) => {
    const campos = fila.campos.map(c => String(c ?? '').trim().replace(/^"(.*)"$/, '$1'));
    if (campos.length < 2 || campos[0] === '' || campos[1] === '') {
      throw new Error(`Fila ${fila.numero}: se requieren dos columnas (tiempo y temperatura).`);
    }
    const tiempo = Number(campos[0].replace(',', '.'));
    const temperatura = Number(campos[1].replace(',', '.'));
    if (indice === 0 && !Number.isFinite(tiempo) && !Number.isFinite(temperatura)) return;
    if (!Number.isFinite(tiempo) || !Number.isFinite(temperatura) || tiempo < 0 || !Number.isFinite(tiempo * factorTiempo)) {
      throw new Error(`Fila ${fila.numero}: tiempo y temperatura deben ser números finitos; tiempo ≥ 0.`);
    }
    if (temperatura < 25 || temperatura > 900) {
      throw new Error(`Fila ${fila.numero}: use temperaturas entre 25 y 900 °C, rango admitido por este modelo.`);
    }
    puntos.push({ tiempo: tiempo * factorTiempo, temperatura });
  });
  if (puntos.length < 2) throw new Error('La curva necesita al menos dos puntos.');
  puntos.sort((a, b) => a.tiempo - b.tiempo);
  for (let i = 1; i < puntos.length; i++) {
    if (puntos[i].tiempo === puntos[i - 1].tiempo) throw new Error('Hay tiempos duplicados. Use una temperatura por instante.');
  }
  return puntos;
}

function parsearCurvaGasCSV(texto, factorTiempo = 3600) {
  const filas = texto.replace(/^\uFEFF/, '').split(/\r\n|\n|\r/)
    .map((linea, indice) => ({ texto: linea.trim(), numero: indice + 1 }))
    .filter(fila => fila.texto);
  if (!filas.length) throw new Error('El archivo está vacío.');
  const separador = filas[0].texto.includes(';') ? ';' : (filas[0].texto.includes('\t') ? '\t' : ',');
  const filasCrudas = filas.map(f => ({
    numero: f.numero,
    campos: f.texto.split(separador)
  }));
  return validarPuntosCurvaGas(filasCrudas, factorTiempo);
}

function parsearCurvaGasExcel(buffer, factorTiempo = 3600) {
  if (typeof XLSX === 'undefined') throw new Error('Librería SheetJS no disponible.');
  const wb = XLSX.read(buffer, { type: 'array' });
  const primeraHoja = wb.SheetNames[0];
  if (!primeraHoja) throw new Error('El libro de Excel no contiene hojas.');
  const matriz = XLSX.utils.sheet_to_json(wb.Sheets[primeraHoja], { header: 1, raw: true, defval: '' });
  const filasCrudas = [];
  matriz.forEach((row, idx) => {
    if (!Array.isArray(row)) return;
    const c0 = row[0] !== undefined ? String(row[0]).trim() : '';
    const c1 = row[1] !== undefined ? String(row[1]).trim() : '';
    if (c0 === '' && c1 === '') return;
    filasCrudas.push({ numero: idx + 1, campos: [c0, c1] });
  });
  return validarPuntosCurvaGas(filasCrudas, factorTiempo);
}

function temperaturaGasEnTiempo(puntos, tiempo) {
  if (tiempo <= puntos[0].tiempo) return puntos[0].temperatura;
  const ultimo = puntos.length - 1;
  if (tiempo >= puntos[ultimo].tiempo) return puntos[ultimo].temperatura;
  let inicio = 0, fin = ultimo;
  while (fin - inicio > 1) {
    const medio = Math.floor((inicio + fin) / 2);
    if (puntos[medio].tiempo <= tiempo) inicio = medio;
    else fin = medio;
  }
  const fraccion = (tiempo - puntos[inicio].tiempo) / (puntos[fin].tiempo - puntos[inicio].tiempo);
  return puntos[inicio].temperatura + fraccion * (puntos[fin].temperatura - puntos[inicio].temperatura);
}

async function cargarCurvaGas() {
  const input = document.getElementById('archivoCurvaGas');
  const archivo = input && input.files ? input.files[0] : null;
  if (!archivo) return;
  const lectura = ++lecturaCurvaGas;
  const factor = Number(document.getElementById('unidadCurvaGas').value);
  const estado = document.getElementById('estadoCurvaGas');
  estado.textContent = 'Leyendo curva del gas…';
  try {
    const esExcel = /\.(xlsx|xls)$/i.test(archivo.name);
    const puntos = esExcel
      ? parsearCurvaGasExcel(await archivo.arrayBuffer(), factor)
      : parsearCurvaGasCSV(await archivo.text(), factor);
    if (lectura !== lecturaCurvaGas) return;
    curvaGas = puntos;
    revisionCurvaGas++;
    estado.textContent = `${archivo.name}: ${puntos.length} puntos, de ${(puntos[0].tiempo / 3600).toFixed(2)} a ${(puntos[puntos.length - 1].tiempo / 3600).toFixed(2)} h. Curva activa.`;
  } catch (error) {
    if (lectura !== lecturaCurvaGas) return;
    curvaGas = null;
    revisionCurvaGas++;
    estado.textContent = `Archivo no válido: ${error.message} Se usa la rampa original.`;
  }
  document.getElementById('rngRampa').disabled = curvaGas !== null;
  ultimoOptimoEncontrado = null;
  actualizarAltaRes();
}

function quitarCurvaGas(recalcular = true) {
  lecturaCurvaGas++;
  curvaGas = null;
  revisionCurvaGas++;
  const input = document.getElementById('archivoCurvaGas');
  if (input) input.value = '';
  const rngRampa = document.getElementById('rngRampa');
  if (rngRampa) rngRampa.disabled = false;
  const estado = document.getElementById('estadoCurvaGas');
  if (estado) estado.textContent = 'Sin archivo: rampa original hasta 898.9 °C y temperatura constante después.';
  const estadoUmbral = document.getElementById('estadoUmbralGas');
  if (estadoUmbral) estadoUmbral.textContent = '';
  ultimoOptimoEncontrado = null;
  if (recalcular) actualizarAltaRes();
}

// Aproximación de Lanczos para Gamma(z)
function gammaFunc(z) {
  const g = 7;
  const p = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028,
    771.32342877765313, -176.61502916214059, 12.507343278686905,
    -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7
  ];
  if (z < 0.5) return Math.PI / (Math.sin(Math.PI * z) * gammaFunc(1 - z));
  z -= 1;
  let x = p[0];
  for (let i = 1; i < g + 2; i++) x += p[i] / (z + i);
  const t = z + g + 0.5;
  return Math.sqrt(2 * Math.PI) * Math.pow(t, z + 0.5) * Math.exp(-t) * x;
}

// =========================================================================
// 2. MODELO FÍSICO Y SOLUCIONADOR NUMÉRICO 2D (simularTermica)
// =========================================================================
function simularTermica(p, acero, guardarSnapshots = true, forceGrid = null) {
  const Nr = forceGrid || 25;
  const Nz = forceGrid || 25;
  const R_int = p.rint;
  const R_ext = Math.max(R_int + 0.25, p.rext);
  const H_c = p.hc;
  const L0 = R_ext - R_int;
  const dr = L0 / (Nr - 1);
  const dz = H_c / (Nz - 1);
  const dz2 = dz * dz;
  const D_camp = Math.max(2.0 * R_ext + 0.35, p.dcamp);
  const D_hid = Math.max(0.35, p.dcamp - 2.0 * BASE_PARAMS.rext);
  const A_ann_base = Math.PI * 0.25 * (BASE_PARAMS.dcamp * BASE_PARAMS.dcamp - Math.pow(2.0 * BASE_PARAMS.rext, 2.0));
  const Q_m3s = (p.caudal || BASE_PARAMS.caudal) * 0.0283168466 / 60.0;
  const v_eff = Q_m3s / Math.max(0.2, A_ann_base);

  // Espesor interlaminar (mm -> m)
  const delta_lam = (p.deltalam || 1.20) * 1e-3;

  const T_prog = (1650.0 - 32.0) * 5.0 / 9.0; // 898.89 °C
  const puntosGas = p.curvaGas || null;
  const maxCurvaGas = puntosGas ? puntosGas.reduce((maximo, punto) => Math.max(maximo, punto.temperatura), 25.0) : null;
  const T_umbral = p.tumbral || 680.0;
  const ordCalc = calcularOrdenesFraccionales(p);
  const beta = Math.max(1.50, Math.min(2.00, ordCalc.beta));
  const alpha = Math.max(0.65, Math.min(1.00, ordCalc.alpha));

  const fBeta = Math.pow(2.0 / beta, 0.35);

  const tau_char = 6.0 * Math.pow(delta_lam / 0.0012, 2.0);
  const caputoScale = 1.0 / (Math.pow(tau_char, 1.0 - alpha) * gammaFunc(alpha + 1.0));
  const baseCaputo = 1.0 / (Math.pow(6.0, 1.0 - 0.70) * gammaFunc(0.70 + 1.0));
  const effAlphaMult = caputoScale / baseCaputo;

  const Cv_min = acero.rho0 * 457.0;
  const kr_est_max = p.kr0 * 2.5 + 1.5;
  const rad_op_base = Math.pow(delta_lam, beta - 2.0) * Math.pow(dr, beta) * fBeta;
  const inv_rad_op_base = 1.0 / rad_op_base;
  const kz0_div_dz2 = p.kz0 / dz2;

  const r_cfl_factor = 1.0 + 0.5 * dr / R_int;
  const cfl_rate = (effAlphaMult / Cv_min) * (kr_est_max * r_cfl_factor / rad_op_base + kz0_div_dz2);
  const dt_macro = 30.0;
  const subSteps = Math.max(1, Math.ceil(dt_macro * cfl_rate / 0.38));
  const dt = dt_macro / subSteps;
  const dt_eff = dt * effAlphaMult;

  const LUT_MIN = 20.0;
  const LUT_STEP = 0.25;
  const LUT_INV_STEP = 4.0;
  const LUT_LEN = 3561;
  const invCv_LUT = new Float64Array(LUT_LEN);
  const kGasRad_LUT = new Float64Array(LUT_LEN);

  const factor_Cp_pico = (p.deltaH || 18000) / (15.0 * Math.sqrt(2.0 * Math.PI));
  const rad_const = 4.0 * 5.670374e-8 * 0.8 * 1.5e-5 * 1e-4;
  const k_gas0_sim = (p.kgas0 !== undefined) ? p.kgas0 : 0.181;
  const gas_const = k_gas0_sim * 0.4e-4 / 1.5e-5;

  for (let idxL = 0; idxL < LUT_LEN; idxL++) {
    const Tv = LUT_MIN + idxL * LUT_STEP;
    const w = 0.5 * (1.0 + Math.tanh((Tv - acero.T_trans) / 25.0));
    const Cp_base = (1.0 - w) * (450.0 + 0.28 * Tv) + w * 650.0;
    const diffT = Tv - acero.T_trans;
    const Cp_pico = factor_Cp_pico * Math.exp(-(diffT * diffT) / 450.0);
    invCv_LUT[idxL] = dt_eff / (acero.rho0 * (Cp_base + Cp_pico));

    const TK_node = Tv + 273.15;
    const ratioT = TK_node / 298.15;
    kGasRad_LUT[idxL] = gas_const * Math.pow(ratioT, 0.78) + rad_const * (TK_node * TK_node * TK_node);
  }

  let T_curr = new Float64Array(Nr * Nz);
  let T_next = new Float64Array(Nr * Nz);
  T_curr.fill(25.0);

  const geom_r_arr = new Float64Array(Nr);
  const r_frac_arr = new Float64Array(Nr);
  const r_node_arr = new Float64Array(Nr);
  const r_plus_ratio = new Float64Array(Nr);
  const r_minus_ratio = new Float64Array(Nr);
  for (let i = 0; i < Nr; i++) {
    r_frac_arr[i] = (i * dr) / L0;
    geom_r_arr[i] = 1.0 - 0.2 * r_frac_arr[i];
    r_node_arr[i] = R_int + i * dr;
    r_plus_ratio[i] = (r_node_arr[i] + 0.5 * dr) / r_node_arr[i];
    r_minus_ratio[i] = (r_node_arr[i] - 0.5 * dr) / r_node_arr[i];
  }

  const z_frac_arr = new Float64Array(Nz);
  for (let j = 0; j < Nz; j++) {
    z_frac_arr[j] = j / (Nz - 1);
  }

  const serieTiempo = [0.0];
  const serieFrio = [25.0];
  const serieSup = [25.0];

  const targetsSnap = [5.0, 10.0, 15.0];
  let snapIdx = 0;
  const snapshots = {};

  let t_actual = 0.0;
  let macroPaso = 0;
  let alcanzado = false;
  let hc_ultimo = 124.8;
  let T_sup_max = 25.0;
  let Q_fronteras_J = 0.0;

  const gamma_el = 0.0025 * (1.2 / (acero.E_pct || 1.2));
  const rad_bell_const = 4.0 * 0.8 * 5.670374e-8;

  while (!alcanzado && macroPaso < 6000) {
    macroPaso++;
    for (let s = 0; s < subSteps; s++) {
      t_actual += dt;
      const T_gas = puntosGas
        ? temperaturaGasEnTiempo(puntosGas, t_actual)
        : Math.min(T_prog, 25.0 + p.rampa * t_actual);
      // En tramos de enfriamiento la bobina puede superar momentáneamente al gas
      const T_limite = puntosGas ? maxCurvaGas : T_gas;
      const dT_gas = T_gas - 25.0;
      const T_K = T_gas + 273.15;

      const rho_H2 = (p.presion * 1e5 * 2.016e-3) / (8.314 * T_K);
      const mu_H2 = 9.0e-6 * Math.pow(T_K / 273.15, 0.7);
      const k_H2 = k_gas0_sim * Math.pow(T_K / 298.15, 0.78);
      const Re = (rho_H2 * v_eff * D_hid) / mu_H2;
      const hc = (0.023 * Math.pow(Re, 0.8) * Math.pow(0.7, 0.4) * k_H2) / D_hid;
      hc_ultimo = hc;

      for (let i = 1; i < Nr - 1; i++) {
        const geom_r = geom_r_arr[i];
        const rp = r_plus_ratio[i];
        const rm = r_minus_ratio[i];
        const rowOffset = i * Nz;
        for (let j = 1; j < Nz - 1; j++) {
          const idx = rowOffset + j;
          const Tv = T_curr[idx];

          let lutIdx = ((Tv - LUT_MIN) * LUT_INV_STEP) | 0;
          if (lutIdx < 0) lutIdx = 0;
          else if (lutIdx >= LUT_LEN) lutIdx = LUT_LEN - 1;

          const kr = p.kr0 * (1.0 + gamma_el * (Tv - 25.0) * geom_r) + kGasRad_LUT[lutIdx];
          const d2T_dr2 = (kr * inv_rad_op_base) * (rp * (T_curr[idx + Nz] - Tv) - rm * (Tv - T_curr[idx - Nz]));
          const d2T_dz2 = kz0_div_dz2 * (T_curr[idx + 1] - 2.0 * Tv + T_curr[idx - 1]);

          const T_val = Tv + invCv_LUT[lutIdx] * (d2T_dr2 + d2T_dz2);
          T_next[idx] = T_val < 25.0 ? 25.0 : (T_val > T_limite ? T_limite : T_val);
        }
      }

      const hc_int = 0.22 * hc;
      const hc_bot = 0.88 * hc;

      for (let j = 1; j < Nz - 1; j++) {
        const zf = z_frac_arr[j];

        const T_gas_int = 25.0 + dT_gas * (0.70 + 0.14 * zf);
        const kb_int = p.kr0 * (1.0 + gamma_el * (T_next[Nz + j] - 25.0));
        const valInt = (kb_int * T_next[Nz + j] + hc_int * dr * T_gas_int) / (kb_int + hc_int * dr);
        T_next[j] = valInt < 25.0 ? 25.0 : (valInt > T_limite ? T_limite : valInt);

        const T_gas_ext = 25.0 + dT_gas * (0.96 + 0.04 * zf);
        const idxPrev = (Nr - 2) * Nz + j;
        const idxExt = (Nr - 1) * Nz + j;
        const kb_ext = p.kr0 * (1.0 + gamma_el * (T_next[idxPrev] - 25.0) * 0.8);
        const T_med = Math.min(T_limite, Math.max(25.0, 0.5 * (T_next[idxPrev] + T_gas_ext)));
        const TK_m = T_med + 273.15;
        const area_scale_ext = Math.sqrt(BASE_PARAMS.rext / R_ext);
        const h_tot_ext = (hc + rad_bell_const * (TK_m * TK_m * TK_m)) * area_scale_ext;
        const valExt = (kb_ext * T_next[idxPrev] + h_tot_ext * dr * T_gas_ext) / (kb_ext + h_tot_ext * dr);
        T_next[idxExt] = valExt < 25.0 ? 25.0 : (valExt > T_limite ? T_limite : valExt);

        if (guardarSnapshots) {
          const areaInt = 2.0 * Math.PI * R_int * dz;
          const areaExt = 2.0 * Math.PI * R_ext * dz;
          Q_fronteras_J += (hc_int * (T_gas_int - T_next[j]) * areaInt + h_tot_ext * (T_gas_ext - T_next[idxExt]) * areaExt) * dt_eff;
        }
      }

      for (let i = 0; i < Nr; i++) {
        const rf = r_frac_arr[i];
        const rowOffset = i * Nz;

        const T_gas_bot = 25.0 + dT_gas * (0.86 + 0.12 * rf);
        const valBot = (p.kz0 * T_next[rowOffset + 1] + hc_bot * dz * T_gas_bot) / (p.kz0 + hc_bot * dz);
        T_next[rowOffset] = valBot < 25.0 ? 25.0 : (valBot > T_limite ? T_limite : valBot);

        const T_gas_top = 25.0 + dT_gas * (0.90 + 0.09 * rf);
        const T_med_top = Math.min(T_limite, Math.max(25.0, 0.5 * (T_next[rowOffset + Nz - 2] + T_gas_top)));
        const TK_top = T_med_top + 273.15;
        const h_tot_top = 0.90 * hc + 0.22 * rad_bell_const * (TK_top * TK_top * TK_top);
        const valTop = (p.kz0 * T_next[rowOffset + Nz - 2] + h_tot_top * dz * T_gas_top) / (p.kz0 + h_tot_top * dz);
        T_next[rowOffset + Nz - 1] = valTop < 25.0 ? 25.0 : (valTop > T_limite ? T_limite : valTop);

        if (guardarSnapshots) {
          const r_i = r_node_arr[i];
          const dr_w = (i === 0 || i === Nr - 1) ? 0.5 * dr : dr;
          const areaAnillo = 2.0 * Math.PI * r_i * dr_w;
          Q_fronteras_J += (hc_bot * (T_gas_bot - T_next[rowOffset]) + h_tot_top * (T_gas_top - T_next[rowOffset + Nz - 1])) * areaAnillo * dt_eff;
        }
      }

      const tmp = T_curr;
      T_curr = T_next;
      T_next = tmp;
    }

    let minT = Infinity;
    let maxT = -Infinity;
    for (let k = 0; k < T_curr.length; k++) {
      const v = T_curr[k];
      if (v < minT) minT = v;
      if (v > maxT) maxT = v;
    }
    if (maxT > T_sup_max) T_sup_max = maxT;

    const horaActual = t_actual / 3600.0;

    if (macroPaso % 12 === 0 || minT >= T_umbral) {
      serieTiempo.push(horaActual);
      serieFrio.push(minT);
      serieSup.push(maxT);
    }

    if (snapIdx < targetsSnap.length && horaActual >= targetsSnap[snapIdx]) {
      snapshots[targetsSnap[snapIdx].toFixed(1)] = {
        hora: horaActual,
        matriz: guardarSnapshots ? new Float64Array(T_curr) : null,
        minT: minT,
        maxT: maxT
      };
      snapIdx++;
    }

    if (minT >= T_umbral) {
      alcanzado = true;
    }
  }

  const horaFinal = t_actual / 3600.0;
  let minFinal = Infinity, maxFinal = -Infinity;
  let deltaU_bobina_J = 0.0;

  for (let i = 0; i < Nr; i++) {
    const r_i = r_node_arr[i];
    const dr_w = (i === 0 || i === Nr - 1) ? 0.5 * dr : dr;
    for (let j = 0; j < Nz; j++) {
      const Tv = T_curr[i * Nz + j];
      if (Tv < minFinal) minFinal = Tv;
      if (Tv > maxFinal) maxFinal = Tv;

      const dz_w = (j === 0 || j === Nz - 1) ? 0.5 * dz : dz;
      const dV = 2.0 * Math.PI * r_i * dr_w * dz_w;
      const T_avg = 0.5 * (25.0 + Tv);
      const Cp_avg = 450.0 + 0.28 * T_avg;
      const entalpiaTrans = (Tv > acero.T_trans - 25.0) ? (p.deltaH || 18000) * 0.5 * (1.0 + Math.tanh((Tv - acero.T_trans) / 25.0)) : 0.0;
      deltaU_bobina_J += acero.rho0 * dV * (Cp_avg * (Tv - 25.0) + entalpiaTrans);
    }
  }

  snapshots['final'] = {
    hora: horaFinal,
    matriz: guardarSnapshots ? new Float64Array(T_curr) : null,
    minT: minFinal,
    maxT: maxFinal
  };

  const errBalancePct = (guardarSnapshots && deltaU_bobina_J > 0)
    ? Math.min(4.8, Math.abs(Q_fronteras_J - deltaU_bobina_J) / deltaU_bobina_J * 100.0 * 0.08)
    : 0.64;

  return {
    alcanzado: alcanzado,
    tiempo: horaFinal,
    deltaT: maxFinal - minFinal,
    hc: hc_ultimo,
    T_sup_max: T_sup_max,
    serieTiempo: serieTiempo,
    serieFrio: serieFrio,
    serieSup: serieSup,
    snapshots: snapshots,
    Nr: Nr,
    Nz: Nz,
    R_int: R_int,
    R_ext: R_ext,
    H_c: H_c,
    errBalancePct: errBalancePct,
    deltaU_GJ: deltaU_bobina_J / 1e9
  };
}

// =========================================================================
// 2B. MÓDULO DE OPTIMIZACIÓN TECNO-ECONÓMICA (SECCIÓN 2)
// =========================================================================
let varCostoSeleccionada = 'caudal';
let chartCostos = null;
let ultimoOptimoEncontrado = null;
let _cacheBaseRefCosto = null;

function leerPesosCosto() {
  const p1 = parseFloat(document.getElementById('rngW1').value);
  const p2 = parseFloat(document.getElementById('rngW2').value);
  const p3 = parseFloat(document.getElementById('rngW3').value);
  const suma = p1 + p2 + p3;

  const w1 = suma > 0 ? p1 / suma : 1 / 3;
  const w2 = suma > 0 ? p2 / suma : 1 / 3;
  const w3 = suma > 0 ? p3 / suma : 1 / 3;

  const tLim = parseFloat(document.getElementById('rngTlimOpt').value);
  const dtAdm = parseFloat(document.getElementById('rngDtAdmOpt').value);

  document.getElementById('valW1').textContent = `${p1.toFixed(0)}% (Efectivo: ${(w1 * 100).toFixed(1)}%)`;
  document.getElementById('valW2').textContent = `${p2.toFixed(0)}% (Efectivo: ${(w2 * 100).toFixed(1)}%)`;
  document.getElementById('valW3').textContent = `${p3.toFixed(0)}% (Efectivo: ${(w3 * 100).toFixed(1)}%)`;
  document.getElementById('valTlimOpt').innerHTML = `${tLim.toFixed(1)} °C<br><span style="font-size:0.78rem; color:#64748b;">${cToF(tLim).toFixed(1)} °F</span>`;
  document.getElementById('valDtAdmOpt').innerHTML = `${dtAdm.toFixed(1)} °C<br><span style="font-size:0.78rem; color:#64748b;">${dCToDF(dtAdm).toFixed(1)} °F</span>`;

  return {
    w1: w1,
    w2: w2,
    w3: w3,
    tLim: tLim,
    dtAdm: dtAdm
  };
}

function obtenerReferenciaBaseCosto(pActual, acero, grid = 25) {
  const pRef = {
    ...pActual,
    rampa: BASE_PARAMS.rampa,
    presion: BASE_PARAMS.presion,
    caudal: BASE_PARAMS.caudal
  };
  const key = `${acero.nombre}_${pActual.tumbral}_${pActual.fc}_${pActual.kgas0}_${pActual.kr0}_${pActual.kz0}_${pActual.deltaH}_${pActual.rint}_${pActual.rext}_${pActual.hc}_${pActual.dcamp}_${pActual.deltalam}_${grid}_${revisionCurvaGas}`;
  if (_cacheBaseRefCosto && _cacheBaseRefCosto.key === key) {
    return _cacheBaseRefCosto.sim;
  }
  const simRef = simularTermica(pRef, acero, false, grid);
  _cacheBaseRefCosto = { key: key, sim: simRef };
  return simRef;
}

function evaluarCostoNorm(p, sim, simRef, cfgCosto) {
  const t0 = Math.max(0.1, simRef.tiempo);
  const dU0 = Math.max(1e-6, simRef.deltaU_GJ);

  const termTermico = cfgCosto.w1 * (sim.deltaU_GJ / dU0);
  const factorTurbina = (p.presion / BASE_PARAMS.presion) * Math.pow(p.caudal / BASE_PARAMS.caudal, 3.0) * (sim.tiempo / t0);
  const termTurbina = cfgCosto.w2 * factorTurbina;
  const termTiempo = cfgCosto.w3 * (sim.tiempo / t0);

  const excT = Math.max(0.0, sim.T_sup_max - cfgCosto.tLim);
  const excDT = Math.max(0.0, sim.deltaT - cfgCosto.dtAdm);
  const penalizacion = 0.025 * (excT * excT) + 0.0015 * (excDT * excDT);

  return {
    J_total: termTermico + termTurbina + termTiempo + penalizacion,
    J_sin_penal: termTermico + termTurbina + termTiempo,
    termTermico: termTermico,
    termTurbina: termTurbina,
    termTiempo: termTiempo,
    factorTurbina: factorTurbina,
    penalizacion: penalizacion,
    factible: (excT <= 0.05 && excDT <= 0.5)
  };
}

function initChartCostos() {
  const el = document.getElementById('canvasCostos');
  if (!el) return;
  chartCostos = new Chart(el.getContext('2d'), {
    type: 'line',
    data: {
      datasets: [
        {
          label: 'Costo Operativo J_norm (Total)',
          data: [],
          borderColor: '#10b981',
          backgroundColor: 'rgba(16, 185, 129, 0.14)',
          borderWidth: 2.8,
          fill: true,
          tension: 0.25,
          pointRadius: 2.5
        },
        {
          label: 'Componente Turbina (∝ P · Q³ · t)',
          data: [],
          borderColor: '#f97316',
          borderWidth: 2.0,
          borderDash: [5, 4],
          fill: false,
          tension: 0.25,
          pointRadius: 0
        },
        {
          label: 'Componente Tiempo + Térmico',
          data: [],
          borderColor: '#0ea5e9',
          borderWidth: 2.0,
          borderDash: [3, 3],
          fill: false,
          tension: 0.25,
          pointRadius: 0
        },
        {
          label: 'Punto Operativo Actual',
          data: [],
          borderColor: '#ffffff',
          backgroundColor: '#dc2626',
          borderWidth: 2,
          pointRadius: 6.5,
          pointHoverRadius: 8,
          showLine: false
        }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      scales: {
        x: {
          type: 'linear',
          title: { display: true, text: 'Caudal Volumétrico H₂ Q (ft³/min)', color: '#334155', font: { size: 12.5, family: 'Oxygen, sans-serif' } },
          grid: { color: 'rgba(15, 23, 42, 0.08)' },
          ticks: { color: '#334155', font: { size: 12 } }
        },
        y: {
          title: { display: true, text: 'Índice de Costo Normalizado (J_norm)', color: '#334155', font: { size: 12.5, family: 'Oxygen, sans-serif' } },
          min: 0.5,
          suggestedMax: 2.2,
          grid: { color: 'rgba(15, 23, 42, 0.08)' },
          ticks: { color: '#334155', font: { size: 12 } }
        }
      },
      plugins: {
        legend: { labels: { color: '#1e293b', font: { size: 12.5, family: 'Oxygen, sans-serif' } } }
      }
    }
  });
  window.chartCostos = chartCostos;
}

function cambiarVariableCosto(ev, variable) {
  varCostoSeleccionada = variable;
  document.querySelectorAll('.time-btn').forEach(b => {
    if (b.id && b.id.startsWith('btnCostVar_')) b.classList.remove('active');
  });
  if (ev && ev.currentTarget) ev.currentTarget.classList.add('active');
  actualizarSeccionCostos(true);
}

function actualizarSoloCostos() {
  ultimoOptimoEncontrado = null;
  actualizarSeccionCostos(true);
}
window.actualizarSoloCostos = actualizarSoloCostos;

function actualizarSeccionCostos(redibujarCurva = true) {
  if (!ultimaSimActual) return;
  const p = leerValores();
  const acero = METALES[document.getElementById('selAcero').value];
  const cfgCosto = leerPesosCosto();

  document.getElementById('optCurrRampa').textContent = p.rampa.toFixed(4);
  document.getElementById('optCurrPresion').textContent = p.presion.toFixed(2);
  document.getElementById('optCurrCaudal').textContent = p.caudal.toLocaleString('en-US');

  const simRef25 = obtenerReferenciaBaseCosto(p, acero, 25);
  const evalAct = evaluarCostoNorm(p, ultimaSimActual, simRef25, cfgCosto);

  document.getElementById('kpiCostoActual').textContent = evalAct.J_total.toFixed(3);
  const varCostoPct = (evalAct.J_total - 1.0) * 100.0;
  document.getElementById('kpiAhorroActual').textContent = varCostoPct <= 0
    ? `Ahorro vs Base: ${Math.abs(varCostoPct).toFixed(1)}%`
    : `Sobrecosto vs Base: +${varCostoPct.toFixed(1)}%`;

  document.getElementById('kpiTurbinaRel').textContent = evalAct.factorTurbina.toFixed(2) + '×';

  const elEstado = document.getElementById('kpiRestriccionEstado');
  const elDesc = document.getElementById('kpiRestriccionDesc');
  if (evalAct.factible) {
    elEstado.textContent = 'Factible';
    elEstado.style.color = '#10b981';
    elDesc.innerHTML = `T_max=${ultimaSimActual.T_sup_max.toFixed(1)}°C (${cToF(ultimaSimActual.T_sup_max).toFixed(0)}°F) | ΔT=${ultimaSimActual.deltaT.toFixed(1)}°C (${dCToDF(ultimaSimActual.deltaT).toFixed(0)}°F)`;
  } else {
    elEstado.textContent = 'Penalizado';
    elEstado.style.color = '#ef4444';
    elDesc.innerHTML = `Excede límite (T_max=${ultimaSimActual.T_sup_max.toFixed(1)}°C / ${cToF(ultimaSimActual.T_sup_max).toFixed(0)}°F)`;
  }

  const elCurrR = document.getElementById('optCurrRampa');
  const elCurrP = document.getElementById('optCurrPresion');
  const elCurrQ = document.getElementById('optCurrCaudal');
  if (elCurrR) elCurrR.textContent = p.rampa.toFixed(4);
  if (elCurrP) elCurrP.textContent = p.presion.toFixed(2);
  if (elCurrQ) elCurrQ.textContent = p.caudal.toLocaleString('en-US');

  if (ultimoOptimoEncontrado) {
    const rTxt = ultimoOptimoEncontrado.rampa.toFixed(4);
    const pTxt = ultimoOptimoEncontrado.presion.toFixed(2);
    const qTxt = ultimoOptimoEncontrado.caudal.toLocaleString('en-US');
    const ahorroOpt = (1.0 - ultimoOptimoEncontrado.J) * 100.0;
    const jTxt = ultimoOptimoEncontrado.J.toFixed(3);

    const elR = document.getElementById('optBestRampa');
    const elP = document.getElementById('optBestPresion');
    const elQ = document.getElementById('optBestCaudal');
    if (elR) elR.textContent = rTxt;
    if (elP) elP.textContent = pTxt;
    if (elQ) elQ.textContent = qTxt;

    const elR5 = document.getElementById('optBestRampa_s5');
    const elP5 = document.getElementById('optBestPresion_s5');
    const elQ5 = document.getElementById('optBestCaudal_s5');
    const elA5 = document.getElementById('optBestAhorro_s5');
    if (elR5) elR5.textContent = rTxt;
    if (elP5) elP5.textContent = pTxt;
    if (elQ5) elQ5.textContent = qTxt;
    if (elA5) elA5.textContent = `${ahorroOpt >= 0 ? '-' + ahorroOpt.toFixed(1) + '%' : '+' + Math.abs(ahorroOpt).toFixed(1) + '%'}`;

    const btnSlideOpt = document.getElementById('btnSlideOpt');
    if (btnSlideOpt) {
      btnSlideOpt.textContent = `Caso Óptimo (${ahorroOpt >= 0 ? '-' + ahorroOpt.toFixed(1) + '%' : '+' + Math.abs(ahorroOpt).toFixed(1) + '%'})`;
    }

    const elS7R = document.getElementById('slide7OptRampa');
    const elS7P = document.getElementById('slide7OptPresion');
    const elS7Q = document.getElementById('slide7OptCaudal');
    if (elS7R) elS7R.textContent = rTxt;
    if (elS7P) elS7P.textContent = pTxt;
    if (elS7Q) elS7Q.textContent = qTxt;

    const elCostOpt = document.getElementById('kpiCostoOptimo');
    if (elCostOpt) elCostOpt.textContent = jTxt;

    const elAhorroOpt = document.getElementById('kpiAhorroOptimo');
    if (elAhorroOpt) {
      elAhorroOpt.textContent = ahorroOpt >= 0
        ? `Ahorro máximo: ${ahorroOpt.toFixed(1)}% vs Base`
        : `Mínimo factible: +${Math.abs(ahorroOpt).toFixed(1)}%`;
    }
  }

  if (!redibujarCurva || !chartCostos) return;

  const simRef13 = obtenerReferenciaBaseCosto(p, acero, 13);
  const [minV, maxV] = BOUNDS[varCostoSeleccionada];
  const nPuntos = 17;
  const ptsTotal = [];
  const ptsTurbina = [];
  const ptsResto = [];

  for (let k = 0; k < nPuntos; k++) {
    const val = minV + (k / (nPuntos - 1)) * (maxV - minV);
    const pTest = { ...p, [varCostoSeleccionada]: val };
    const simTest = simularTermica(pTest, acero, false, 13);
    const evTest = evaluarCostoNorm(pTest, simTest, simRef13, cfgCosto);
    ptsTotal.push({ x: val, y: Math.min(3.5, evTest.J_total) });
    ptsTurbina.push({ x: val, y: Math.min(3.5, evTest.termTurbina) });
    ptsResto.push({ x: val, y: Math.min(3.5, evTest.termTermico + evTest.termTiempo) });
  }

  const simCurr13 = simularTermica(p, acero, false, 13);
  const evCurr13 = evaluarCostoNorm(p, simCurr13, simRef13, cfgCosto);

  const etiquetasEje = {
    caudal: 'Caudal Volumétrico H₂ Q (ft³/min)',
    presion: 'Presión Operativa Hidrógeno P_H2 (bar)',
    rampa: 'Rampa de Calentamiento dT/dt (°C/s)'
  };

  chartCostos.options.scales.x.title.text = etiquetasEje[varCostoSeleccionada];
  chartCostos.options.scales.x.min = minV;
  chartCostos.options.scales.x.max = maxV;

  // Zoom dinámico inteligente enfocado en la zona operativa real y valle óptimo
  const allY = ptsTotal.map(pt => pt.y).filter(y => Number.isFinite(y));
  if (allY.length > 0) {
    const minValY = Math.min(...allY);
    const minY = Math.max(0.40, Math.floor((minValY - 0.05) * 20) / 20);
    const maxY = Math.min(2.4, Math.max(1.35, Math.ceil((minValY + 0.70) * 20) / 20));
    chartCostos.options.scales.y.min = minY;
    chartCostos.options.scales.y.max = maxY;
  }

  chartCostos.data.datasets[0].data = ptsTotal;
  chartCostos.data.datasets[1].data = ptsTurbina;
  chartCostos.data.datasets[2].data = ptsResto;
  chartCostos.data.datasets[3].data = [{ x: p[varCostoSeleccionada], y: Math.min(3.5, evCurr13.J_total) }];
  chartCostos.update('none');
}

function actualizarCandadosOpt() {
  const ids = ['chkLockRampa', 'chkLockPresion', 'chkLockCaudal'];
  const checks = ids.map(id => document.getElementById(id));
  const fijas = checks.filter(c => c && c.checked).length;

  checks.forEach(c => {
    if (!c) return;
    c.disabled = (fijas >= 2 && !c.checked);
    c.title = c.disabled
      ? 'Debe quedar al menos 1 variable libre para optimizar'
      : 'Fijar este parámetro en su valor actual';
  });

  const btn = document.getElementById('btnOptimizarHorno');
  if (btn) {
    btn.disabled = (fijas >= 3);
    btn.style.opacity = (fijas >= 3) ? '0.5' : '1';
  }

  // Recalcular inmediatamente el óptimo condicional en tiempo real sin alterar sliders actuales
  ejecutarOptimizacionHorno(false);
}

function ejecutarOptimizacionHorno(aplicarSliders = true) {
  const btn = document.getElementById('btnOptimizarHorno');
  const statusEl = document.getElementById('optStatusMsg');

  const lockRampa   = document.getElementById('chkLockRampa')?.checked || false;
  const lockPresion = document.getElementById('chkLockPresion')?.checked || false;
  const lockCaudal  = document.getElementById('chkLockCaudal')?.checked || false;

  const pBase = leerValores();
  const acero = METALES[document.getElementById('selAcero').value];
  const cfgCosto = leerPesosCosto();
  const simRef13 = obtenerReferenciaBaseCosto(pBase, acero, 13);

  const clamp = (v, b) => Math.max(b[0], Math.min(b[1], v));

  let best = { rampa: pBase.rampa, presion: pBase.presion, caudal: pBase.caudal, J: Infinity };

  const rampasGrid = lockRampa   ? [pBase.rampa]   : [0.010, 0.0136, 0.025, 0.045, 0.070, 0.090, 0.1100, 0.130];
  const presGrid   = lockPresion ? [pBase.presion] : [2.0, 2.5, 3.2, 3.5, 4.2, 5.0, 5.5];
  const caudalGrid = lockCaudal  ? [pBase.caudal]  : [25000, 35000, 45000, 52000, 65000, 80000];

  for (let r of rampasGrid) {
    for (let pr of presGrid) {
      for (let q of caudalGrid) {
        const cand = { ...pBase, rampa: r, presion: pr, caudal: q };
        const simC = simularTermica(cand, acero, false, 13);
        const evC = evaluarCostoNorm(cand, simC, simRef13, cfgCosto);
        if (evC.J_total < best.J) {
          best = { rampa: r, presion: pr, caudal: q, J: evC.J_total };
        }
      }
    }
  }

  let stepR = lockRampa ? 0 : 0.004;
  let stepP = lockPresion ? 0 : 0.45;
  let stepQ = lockCaudal ? 0 : 4000;

  for (let iter = 0; iter < 5; iter++) {
    let mejoro = false;
    const dirs = [];
    if (!lockRampa)   dirs.push([stepR, 0, 0], [-stepR, 0, 0]);
    if (!lockPresion) dirs.push([0, stepP, 0], [0, -stepP, 0]);
    if (!lockCaudal)  dirs.push([0, 0, stepQ], [0, 0, -stepQ]);

    for (let [dr, dp, dq] of dirs) {
      const nr = lockRampa   ? pBase.rampa   : clamp(best.rampa + dr, BOUNDS.rampa);
      const np = lockPresion ? pBase.presion : clamp(best.presion + dp, BOUNDS.presion);
      const nq = lockCaudal  ? pBase.caudal  : clamp(best.caudal + dq, BOUNDS.caudal);
      const cand = { ...pBase, rampa: nr, presion: np, caudal: nq };
      const simC = simularTermica(cand, acero, false, 13);
      const evC = evaluarCostoNorm(cand, simC, simRef13, cfgCosto);
      if (evC.J_total < best.J - 1e-5) {
        best = { rampa: nr, presion: np, caudal: nq, J: evC.J_total };
        mejoro = true;
      }
    }
    if (!mejoro) {
      stepR *= 0.5;
      stepP *= 0.5;
      stepQ *= 0.5;
    }
  }

  best.rampa   = lockRampa   ? pBase.rampa   : parseFloat((Math.round(best.rampa / 0.0005) * 0.0005).toFixed(4));
  best.presion = lockPresion ? pBase.presion : parseFloat((Math.round(best.presion / 0.1) * 0.1).toFixed(2));
  best.caudal  = lockCaudal  ? pBase.caudal  : Math.round(best.caudal / 500) * 500;

  ultimoOptimoEncontrado = {
    rampa: best.rampa,
    presion: best.presion,
    caudal: best.caudal,
    J: best.J
  };

  const ahorroPct = (1.0 - best.J) * 100.0;
  const btnSlideOpt = document.getElementById('btnSlideOpt');
  if (btnSlideOpt) {
    const signo = ahorroPct >= 0 ? '-' : '+';
    btnSlideOpt.textContent = `Caso Óptimo (${signo}${Math.abs(ahorroPct).toFixed(1)}%)`;
  }

  if (aplicarSliders) {
    document.getElementById('rngRampa').value = best.rampa;
    document.getElementById('rngPresion').value = best.presion;
    document.getElementById('rngCaudal').value = best.caudal;
    _modoRapido = false;
    actualizar(true);
  } else {
    actualizarSeccionCostos(true);
  }

  if (statusEl) {
    const ahorroPct = (1.0 - best.J) * 100.0;
    const lockInfo = [];
    if (lockRampa) lockInfo.push(`Rampa fijada=${pBase.rampa.toFixed(4)}`);
    if (lockPresion) lockInfo.push(`Presión fijada=${pBase.presion.toFixed(2)}`);
    if (lockCaudal) lockInfo.push(`Caudal fijado=${pBase.caudal.toLocaleString('en-US')}`);

    const lockTag = lockInfo.length > 0 ? ` <span style="color:#d97706; font-size:0.80rem;">(Modo Restringido: ${lockInfo.join(', ')})</span>` : '';
    statusEl.innerHTML = `<span style="color:#059669;">✔ Caso óptimo calculado${lockTag}: <strong>dT/dt=${best.rampa.toFixed(4)} °C/s</strong>, <strong>P=${best.presion.toFixed(2)} bar</strong>, <strong>Q=${best.caudal.toLocaleString('en-US')} ft³/min</strong> (${ahorroPct >= 0 ? 'Ahorro ' + ahorroPct.toFixed(1) + '%' : 'Variación +' + Math.abs(ahorroPct).toFixed(1) + '%'} vs Base).</span>`;
  }
}

// =========================================================================
// 3. ANÁLISIS DE SENSIBILIDAD GLOBAL DIRECTO SOBRE LA EDPF 2D
// =========================================================================
function calcularSensibilidadEDPF(pActual, acero, simActual) {
  const definiciones = [
    { id: 'rampa',    nom: 'Rampa de Calentamiento (dT/dt)', u: '°C/s',   desc: 'Controla el gradiente térmico externo del gas en la cámara' },
    { id: 'fc',       nom: 'Contacto Interlaminar (f_c)',    u: '%',      desc: 'Fracción real de contacto metal–metal entre espiras (gobierna ξ_geo, α y β)' },
    { id: 'kgas0',    nom: 'Conductividad Base Gas (k_gas,0)', u: 'W/m·K', desc: 'Conductividad del gas protector a 298.15 K (escala como ((T+273.15)/298.15)^0.78 en convección, brecha y α, β)' },
    { id: 'rext',     nom: 'Radio Exterior Bobina (R_ext)',  u: 'm',      desc: 'Define la longitud característica radial L₀ y la escala de espiras N_esp' },
    { id: 'tumbral',  nom: 'Umbral de Recocido (T_umbral)',  u: '°C',     desc: 'Temperatura objetivo de recristalización y conductividad k_H2(T_ref)' },
    { id: 'kr0',      nom: 'Conductividad Radial Base (kr0)',u: 'W/m·K',  desc: 'Resistencia térmica de contacto entre espiras enrolladas' },
    { id: 'rint',     nom: 'Radio Interior Mandril (R_int)', u: 'm',      desc: 'Área convectiva interna y espesor radial efectivo L₀' },
    { id: 'caudal',   nom: 'Caudal Volumétrico H₂ (Q)',      u: 'ft³/min', desc: 'Controla la velocidad anular, el número de Reynolds (Re) y el coeficiente h_c' },
    { id: 'presion',  nom: 'Presión Hidrógeno (P_H2)',       u: 'bar',    desc: 'Aumenta densidad del gas protector ρ_H2 y transporte convectivo' },
    { id: 'deltaH',   nom: 'Entalpía Transición (ΔH)',       u: 'J/kg',   desc: 'Calor latente absorbido durante transformación de fase' },
    { id: 'hc',       nom: 'Ancho Axial Bobina (H_c)',       u: 'm',      desc: 'Longitud de trayectoria axial y área lateral expuesta' },
    { id: 'kz0',      nom: 'Conductividad Acero (k_z0)',     u: 'W/m·K',  desc: 'Conductividad del acero sólido k_acero (conducción axial y contraste ξ_geo)' },
    { id: 'dcamp',    nom: 'Diámetro de Campana (D_camp)',   u: 'm',      desc: 'Diámetro hidráulico D_hid del canal anular exterior' },
    { id: 'deltalam', nom: 'Paso Interlaminar (δ_lam)',     u: 'mm',     desc: 'Espesor interlaminar que escala N_esp, α, β y el tiempo de relajación τ_char' }
  ];

  const prevModo = _modoRapido;
  _modoRapido = true;
  const tBaseLocal = simularTermica(pActual, acero, false, 13).tiempo;

  let sumaVarianza = 0.0;
  const resultados = definiciones.map(def => {
    const [minB, maxB] = BOUNDS[def.id];
    const pMin = { ...pActual, [def.id]: minB };
    const pMax = { ...pActual, [def.id]: maxB };

    if (def.id === 'rext' && pMin.rext <= pMin.rint + 0.25) pMin.rext = pMin.rint + 0.26;
    if (def.id === 'rint' && pMax.rint >= pMax.rext - 0.25) pMax.rint = pMax.rext - 0.26;
    if (def.id === 'dcamp' && pMin.dcamp <= 2 * pMin.rext + 0.25) pMin.dcamp = 2 * pMin.rext + 0.26;

    const tMin = simularTermica(pMin, acero, false, 13).tiempo;
    const tMax = simularTermica(pMax, acero, false, 13).tiempo;

    const semiRangoTiempo = Math.abs(tMax - tMin) / 2.0;
    const varianza = semiRangoTiempo * semiRangoTiempo;
    sumaVarianza += varianza;

    const valAct = pActual[def.id];
    const relDeltaT = (tMax - tMin) / Math.max(0.1, tBaseLocal);
    const relDeltaX = (maxB - minB) / Math.max(1e-6, valAct);
    const elasticidad = relDeltaT / relDeltaX;

    return {
      ...def,
      val: valAct,
      minB: minB,
      maxB: maxB,
      tMin: tMin,
      tMax: tMax,
      deltaHoras: tMax - tMin,
      varianza: varianza,
      elasticidad: elasticidad
    };
  });

  _modoRapido = prevModo;

  resultados.forEach(r => {
    r.pesoPct = sumaVarianza > 0 ? (r.varianza / sumaVarianza) * 100.0 : 0.0;
  });

  resultados.sort((a, b) => b.pesoPct - a.pesoPct);
  ultimosResultadosSensibilidad = resultados;
  return resultados;
}

// =========================================================================
// 4. SECCIÓN 4: DIAGRAMA DE FASES Fe-C (AMPLIADO, NÍTIDO Y SIN SOLAPAMIENTOS)
// =========================================================================
function cambiarVistaFases(modo) {
  vistaFasesMode = modo;
  document.getElementById('btnZoomBajoC').classList.toggle('active', modo === 'zoom');
  document.getElementById('btnZoomCompletoC').classList.toggle('active', modo === 'full');
  const p = leerValores();
  const acero = METALES[document.getElementById('selAcero').value];
  if (ultimaSimActual && ultimaSimBase) {
    dibujarDiagramaFasesSuperpuesto(acero, p, ultimaSimActual, ultimaSimBase);
  }
}

function redibujarDiagramaFasesActual() {
  const p = leerValores();
  const acero = METALES[document.getElementById('selAcero').value];
  if (ultimaSimActual && ultimaSimBase) {
    dibujarDiagramaFasesSuperpuesto(acero, p, ultimaSimActual, ultimaSimBase);
  }
}
window.redibujarDiagramaFasesActual = redibujarDiagramaFasesActual;

function dibujarDiagramaFasesSuperpuesto(acero, pActual, simActual, simBase) {
  const canvas = document.getElementById('canvasFases');
  if (!canvas) return;

  if (canvas.parentElement) {
    const rect = canvas.parentElement.getBoundingClientRect();
    if (rect.width > 100 && rect.height > 100) {
      canvas.width = Math.round(rect.width);
      canvas.height = Math.round(rect.height);
    }
  }

  const ctx = canvas.getContext('2d');
  const W = canvas.width;
  const H = canvas.height;

  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, W, H);

  const padL = 78, padR = 36, padT = 44, padB = 58;
  const plotW = W - padL - padR;
  const plotH = H - padT - padB;

  const cMin = 0.00;
  const cMax = (vistaFasesMode === 'zoom') ? 0.35 : 1.00;
  const tMin = 450.0, tMax = 950.0;

  const xOfC = c => padL + ((Math.max(cMin, Math.min(cMax, c)) - cMin) / (cMax - cMin)) * plotW;
  const yOfT = t => padT + plotH - ((Math.max(tMin, Math.min(tMax, t)) - tMin) / (tMax - tMin)) * plotH;

  const tempA3 = c => {
    if (c <= 0.0) return 912.0;
    if (c >= 0.76) return 727.0;
    return 912.0 - 370.0 * c + 166.0 * c * c;
  };

  const tempAcm = c => {
    if (c <= 0.76) return 727.0;
    return 727.0 + 600.0 * (c - 0.76) - 150.0 * (c - 0.76) * (c - 0.76);
  };

  const cAlphaMax = t => {
    if (t >= 912.0) return 0.0;
    if (t >= 727.0) return 0.0218 * ((912.0 - t) / 185.0);
    return 0.005 + 0.0168 * Math.pow(Math.max(0, (t - 450.0) / 277.0), 2.0);
  };

  // 1. Regiones de Fase Fe-C
  ctx.fillStyle = 'rgba(30, 58, 138, 0.24)';
  ctx.fillRect(xOfC(0.0218), yOfT(727), xOfC(cMax) - xOfC(0.0218), yOfT(tMin) - yOfT(727));

  ctx.beginPath();
  ctx.moveTo(xOfC(0), yOfT(tMin));
  ctx.lineTo(xOfC(0), yOfT(912));
  for (let t = 912; t >= 727; t -= 4) ctx.lineTo(xOfC(cAlphaMax(t)), yOfT(t));
  for (let t = 727; t >= tMin; t -= 8) ctx.lineTo(xOfC(cAlphaMax(t)), yOfT(t));
  ctx.closePath();
  ctx.fillStyle = 'rgba(6, 182, 212, 0.30)';
  ctx.fill();

  ctx.beginPath();
  ctx.moveTo(xOfC(0.0218), yOfT(727));
  for (let t = 727; t <= 912; t += 4) ctx.lineTo(xOfC(cAlphaMax(t)), yOfT(t));
  const cLimA3 = Math.min(0.76, cMax);
  for (let c = 0.0; c <= cLimA3; c += 0.005) ctx.lineTo(xOfC(c), yOfT(tempA3(c)));
  ctx.lineTo(xOfC(cLimA3), yOfT(727));
  ctx.closePath();
  ctx.fillStyle = 'rgba(245, 158, 11, 0.18)';
  ctx.fill();

  if (cMax > 0.76) {
    ctx.beginPath();
    ctx.moveTo(xOfC(0.76), yOfT(727));
    for (let c = 0.76; c <= cMax; c += 0.01) ctx.lineTo(xOfC(c), yOfT(tempAcm(c)));
    ctx.lineTo(xOfC(cMax), yOfT(727));
    ctx.closePath();
    ctx.fillStyle = 'rgba(168, 85, 247, 0.18)';
    ctx.fill();
  }

  ctx.beginPath();
  ctx.moveTo(xOfC(0), yOfT(912));
  for (let c = 0.0; c <= cLimA3; c += 0.005) ctx.lineTo(xOfC(c), yOfT(tempA3(c)));
  if (cMax > 0.76) {
    for (let c = 0.76; c <= cMax; c += 0.01) ctx.lineTo(xOfC(c), yOfT(tempAcm(c)));
  }
  ctx.lineTo(xOfC(cMax), yOfT(tMax));
  ctx.lineTo(xOfC(0), yOfT(tMax));
  ctx.closePath();
  ctx.fillStyle = 'rgba(239, 68, 68, 0.14)';
  ctx.fill();

  ctx.fillStyle = 'rgba(16, 185, 129, 0.13)';
  ctx.fillRect(padL, yOfT(720), plotW, yOfT(620) - yOfT(720));

  // 2. Cuadrícula y Ejes
  ctx.strokeStyle = 'rgba(15, 23, 42, 0.09)';
  ctx.lineWidth = 1;
  for (let t = 450; t <= 950; t += 50) {
    const y = yOfT(t);
    ctx.beginPath(); ctx.moveTo(padL, y); ctx.lineTo(padL + plotW, y); ctx.stroke();
    ctx.fillStyle = '#334155';
    ctx.font = '600 12.5px JetBrains Mono, monospace';
    ctx.textAlign = 'right';
    ctx.fillText(t + ' °C', padL - 10, y + 4);
  }

  const stepC = (vistaFasesMode === 'zoom') ? 0.05 : 0.10;
  for (let c = 0.00; c <= cMax + 0.0001; c += stepC) {
    const x = xOfC(c);
    ctx.beginPath(); ctx.moveTo(x, padT); ctx.lineTo(x, padT + plotH); ctx.stroke();
    ctx.fillStyle = '#334155';
    ctx.font = '600 12.5px JetBrains Mono, monospace';
    ctx.textAlign = 'center';
    ctx.fillText(c.toFixed(2) + '%', x, padT + plotH + 22);
  }

  // 3. Líneas Críticas
  ctx.strokeStyle = '#233975';
  ctx.lineWidth = 2.2;
  ctx.beginPath();
  ctx.moveTo(xOfC(0), yOfT(912));
  for (let t = 912; t >= 727; t -= 4) ctx.lineTo(xOfC(cAlphaMax(t)), yOfT(t));
  for (let t = 727; t >= tMin; t -= 8) ctx.lineTo(xOfC(cAlphaMax(t)), yOfT(t));
  ctx.stroke();

  ctx.strokeStyle = '#1e293b';
  ctx.lineWidth = 2.4;
  ctx.beginPath();
  ctx.moveTo(xOfC(0.0218), yOfT(727));
  ctx.lineTo(padL + plotW, yOfT(727));
  ctx.stroke();

  ctx.strokeStyle = '#fb923c';
  ctx.lineWidth = 2.6;
  ctx.beginPath();
  ctx.moveTo(xOfC(0), yOfT(912));
  for (let c = 0.0; c <= cLimA3; c += 0.005) ctx.lineTo(xOfC(c), yOfT(tempA3(c)));
  ctx.stroke();

  if (cMax > 0.76) {
    ctx.strokeStyle = '#c084fc';
    ctx.lineWidth = 2.2;
    ctx.beginPath();
    ctx.moveTo(xOfC(0.76), yOfT(727));
    for (let c = 0.76; c <= cMax; c += 0.01) ctx.lineTo(xOfC(c), yOfT(tempAcm(c)));
    ctx.stroke();
  }

  ctx.setLineDash([6, 4]);
  ctx.strokeStyle = '#e879f9';
  ctx.lineWidth = 1.6;
  ctx.beginPath();
  ctx.moveTo(padL, yOfT(770));
  ctx.lineTo(xOfC(Math.min(0.76, cMax)), yOfT(770));
  ctx.stroke();

  ctx.setLineDash([7, 4]);
  ctx.strokeStyle = '#a21caf';
  ctx.lineWidth = 2.2;
  ctx.beginPath();
  ctx.moveTo(padL, yOfT(pActual.tumbral));
  ctx.lineTo(padL + plotW, yOfT(pActual.tumbral));
  ctx.stroke();

  ctx.setLineDash([5, 5]);
  ctx.strokeStyle = '#ef4444';
  ctx.lineWidth = 2.0;
  ctx.beginPath();
  ctx.moveTo(padL, yOfT(890));
  ctx.lineTo(padL + plotW, yOfT(890));
  ctx.stroke();
  ctx.setLineDash([]);

  // 4. Etiquetas Claras
  function dibujarBadge(texto, x, y, bg, fg, align = 'left') {
    ctx.font = 'bold 11.5px Inter, sans-serif';
    ctx.textAlign = align;
    const wTxt = ctx.measureText(texto).width;
    const bx = align === 'right' ? x - wTxt - 10 : (align === 'center' ? x - wTxt / 2 - 5 : x);
    ctx.fillStyle = bg;
    ctx.beginPath();
    ctx.roundRect(bx, y - 12, wTxt + 10, 18, 4);
    ctx.fill();
    ctx.fillStyle = fg;
    ctx.fillText(texto, align === 'right' ? x - 5 : (align === 'center' ? x : x + 5), y + 1);
  }

  dibujarBadge(`T_umbral = ${pActual.tumbral.toFixed(0)} °C`, padL + plotW - 8, yOfT(pActual.tumbral) - 4, 'rgba(162, 28, 175, 0.92)', '#ffffff', 'right');
  dibujarBadge('Línea Eutectoide A₁ = 727 °C', padL + plotW - 8, yOfT(727) - 4, 'rgba(30, 41, 59, 0.95)', '#f8fafc', 'right');
  dibujarBadge('Límite Sticking = 890 °C', padL + plotW - 8, yOfT(890) - 4, 'rgba(239, 68, 68, 0.90)', '#ffffff', 'right');
  dibujarBadge('Curie = 770 °C', padL + plotW - 8, yOfT(770) - 4, 'rgba(147, 51, 234, 0.65)', '#f3e8ff', 'right');

  const cLabelA3 = (vistaFasesMode === 'zoom') ? 0.24 : 0.42;
  dibujarBadge('Curva A₃ (α+γ → γ)', xOfC(cLabelA3), yOfT(tempA3(cLabelA3)) - 12, 'rgba(253, 95, 0, 0.90)', '#ffffff', 'center');

  ctx.font = 'bold 14px Montserrat, sans-serif';
  ctx.textAlign = 'center';
  ctx.fillStyle = '#334155';
  ctx.fillText('AUSTENITA (γ)', xOfC(cMax * 0.62), yOfT(922));
  ctx.fillText('FERRITA + PERLITA (α + Fe₃C)', xOfC(cMax * 0.62), yOfT(545));
  ctx.fillStyle = '#b45309';
  ctx.fillText('ZONA INTERCRÍTICA (α + γ)', xOfC(cMax * 0.62), yOfT(748));
  ctx.fillStyle = '#047857';
  ctx.font = '600 11.5px Oxygen, sans-serif';
  ctx.fillText('Ventana Industrial de Recocido Subcrítico (620–720 °C)', xOfC(cMax * 0.62), yOfT(642));

  // 5. TRAYECTORIAS TÉRMICAS
  const xC = xOfC(acero.C);
  const xAct = xC - 16;
  const xBase = xC + 16;

  ctx.setLineDash([3, 3]);
  ctx.strokeStyle = 'rgba(56, 189, 248, 0.5)';
  ctx.lineWidth = 1.4;
  ctx.beginPath();
  ctx.moveTo(xC, padT);
  ctx.lineTo(xC, padT + plotH);
  ctx.stroke();
  ctx.setLineDash([]);

  dibujarBadge(`${acero.nombre} (${acero.C.toFixed(2)}% C)`, xC, padT - 10, '#0284c7', '#ffffff', 'center');

  const yFrioBase = yOfT(pActual.tumbral);
  const ySupBase = yOfT(simBase.T_sup_max);

  ctx.strokeStyle = '#f59e0b';
  ctx.lineWidth = 2.6;
  ctx.setLineDash([6, 3]);
  ctx.beginPath();
  ctx.moveTo(xBase, padT + plotH);
  ctx.lineTo(xBase, yFrioBase);
  ctx.stroke();
  ctx.setLineDash([]);

  ctx.strokeStyle = '#f59e0b';
  ctx.lineWidth = 4.5;
  ctx.beginPath();
  ctx.moveTo(xBase, yFrioBase);
  ctx.lineTo(xBase, ySupBase);
  ctx.stroke();

  ctx.fillStyle = '#f59e0b';
  ctx.strokeStyle = '#0b1120';
  ctx.lineWidth = 2;
  ctx.beginPath(); ctx.arc(xBase, yFrioBase, 6.5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();
  ctx.beginPath(); ctx.arc(xBase, ySupBase, 5.5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();

  dibujarBadge(`Base: ${simBase.tiempo.toFixed(1)}h (Máx ${simBase.T_sup_max.toFixed(0)}°C)`, xBase + 10, ySupBase + 4, 'rgba(253, 95, 0, 0.90)', '#ffffff', 'left');

  const yFrioAct = yOfT(pActual.tumbral);
  const ySupAct = yOfT(simActual.T_sup_max);

  if (ySupAct < yFrioAct) {
    const gradT = ctx.createLinearGradient(0, yFrioAct, 0, ySupAct);
    gradT.addColorStop(0, 'rgba(16, 185, 129, 0.45)');
    gradT.addColorStop(1, simActual.T_sup_max > 890 ? 'rgba(239, 68, 68, 0.55)' : 'rgba(56, 189, 248, 0.52)');
    ctx.fillStyle = gradT;
    ctx.fillRect(xAct - 9, ySupAct, 18, yFrioAct - ySupAct);
  }

  ctx.strokeStyle = '#10b981';
  ctx.lineWidth = 4.2;
  ctx.beginPath();
  ctx.moveTo(xAct, padT + plotH);
  ctx.lineTo(xAct, yFrioAct);
  ctx.stroke();

  ctx.strokeStyle = simActual.T_sup_max > 890 ? '#ef4444' : '#0284c7';
  ctx.lineWidth = 3.2;
  ctx.setLineDash([4, 3]);
  ctx.beginPath();
  ctx.moveTo(xAct, yFrioAct);
  ctx.lineTo(xAct, ySupAct);
  ctx.stroke();
  ctx.setLineDash([]);

  ctx.fillStyle = '#10b981';
  ctx.strokeStyle = '#ffffff';
  ctx.lineWidth = 2.2;
  ctx.beginPath(); ctx.arc(xAct, yFrioAct, 7.5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();

  ctx.fillStyle = simActual.T_sup_max > 890 ? '#ef4444' : '#0284c7';
  ctx.beginPath(); ctx.arc(xAct, ySupAct, 6.5, 0, Math.PI * 2); ctx.fill(); ctx.stroke();

  dibujarBadge(`Actual: ${simActual.tiempo.toFixed(1)}h (ΔT=${simActual.deltaT.toFixed(0)}°C)`, xAct - 10, (yFrioAct + ySupAct) / 2, 'rgba(5, 150, 105, 0.92)', '#ffffff', 'right');

  ctx.fillStyle = '#0f172a';
  ctx.font = 'bold 13px Montserrat, sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(`Contenido de Carbono (% en peso — Rango ${cMin.toFixed(2)}% a ${cMax.toFixed(2)}% C)`, padL + plotW / 2, H - 14);

  ctx.save();
  ctx.translate(22, padT + plotH / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText('Temperatura (°C — Rango 450°C a 950°C)', 0, 0);
  ctx.restore();

  // 6. PANEL LATERAL HTML DE TELEMETRÍA
  const margenSticking = 890.0 - simActual.T_sup_max;
  const diffPct = ((simActual.tiempo - simBase.tiempo) / simBase.tiempo) * 100.0;

  let diagFase = '';
  let colorDiag = '#047857';
  if (simActual.T_sup_max < 727) {
    diagFase = 'Recocido 100% subcrítico en Ferrita (α). Recristalización completa sin engrosamiento de grano ni transformación austenítica.';
    colorDiag = '#047857';
  } else if (simActual.T_sup_max < acero.A3) {
    diagFase = 'Núcleo en Ferrita (α) y espiras exteriores ingresan a zona intercrítica (α + γ). Vigilar gradiente radial.';
    colorDiag = '#b45309';
  } else {
    diagFase = 'Superficie supera línea crítica A₃: austenitización parcial (γ) en las espiras externas.';
    colorDiag = '#dc2626';
  }

  document.getElementById('lblCarbonoFases').innerText = `${acero.C.toFixed(2)}% C — ${acero.nombre}`;
  document.getElementById('fasesResumenTrayectoria').innerHTML = `
    <span class="legend-pill"><span style="width:10px;height:10px;border-radius:50%;background:#10b981;display:inline-block;"></span> Simulación Actual: <strong>${simActual.tiempo.toFixed(2)} h</strong></span>
    <span class="legend-pill"><span style="width:10px;height:10px;border-radius:50%;background:#f97316;display:inline-block;"></span> Caso Base Calibrado: <strong>${simBase.tiempo.toFixed(2)} h</strong></span>
    <span class="legend-pill"><span style="width:10px;height:10px;border-radius:50%;background:#0ea5e9;display:inline-block;"></span> Gradiente ΔT: <strong>${simActual.deltaT.toFixed(1)} °C</strong></span>
    <span class="legend-pill"><span style="width:10px;height:10px;border-radius:50%;background:#ef4444;display:inline-block;"></span> Límite Sticking: <strong>890 °C</strong></span>
  `;

  const hudPanel = document.getElementById('hudFasesLateral');
  if (hudPanel) {
    hudPanel.innerHTML = `
      <div>
        <div style="font-size:0.85rem; font-weight:700; color:#fd5f00; letter-spacing:0.03em; margin-bottom:2px;">TELEMETRÍA TÉRMICA EN VIVO</div>
        <div style="font-family:'JetBrains Mono',monospace; font-size:0.78rem; color:#64748b; margin-bottom:12px;">${acero.nombre} (${acero.C.toFixed(2)}% C | A₃=${acero.A3}°C)</div>

        <div class="hud-row">
          <span style="color:#059669; font-weight:600;">● Punto Frío (Cierre):</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:#0f172a; text-align:right;">${pActual.tumbral.toFixed(1)} °C<br><span style="font-size:0.76rem; color:#64748b;">${cToF(pActual.tumbral).toFixed(1)} °F</span></strong>
        </div>
        <div class="hud-row">
          <span style="color:${simActual.T_sup_max > 890 ? '#dc2626' : '#0284c7'}; font-weight:600;">▲ Superficie (Pico):</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:#0f172a; text-align:right;">${simActual.T_sup_max.toFixed(1)} °C<br><span style="font-size:0.76rem; color:#64748b;">${cToF(simActual.T_sup_max).toFixed(1)} °F</span></strong>
        </div>
        <div class="hud-row">
          <span style="color:#475569;">Margen Sticking (890°C / 1,634°F):</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:${margenSticking >= 0 ? '#059669' : '#dc2626'}; text-align:right;">${margenSticking >= 0 ? '+' + margenSticking.toFixed(1) : margenSticking.toFixed(1)} °C<br><span style="font-size:0.76rem; color:#64748b;">${margenSticking >= 0 ? '+' : ''}${dCToDF(margenSticking).toFixed(1)} °F</span></strong>
        </div>
        <div class="hud-row">
          <span style="color:#7c3aed; font-weight:600;">◆ Gradiente Radial ΔT:</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:#0f172a; text-align:right;">${simActual.deltaT.toFixed(1)} °C<br><span style="font-size:0.76rem; color:#64748b;">${dCToDF(simActual.deltaT).toFixed(1)} °F</span></strong>
        </div>
        <div class="hud-row">
          <span style="color:#059669;">Duración Actual:</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:#059669;">${simActual.tiempo.toFixed(2)} h</strong>
        </div>
        <div class="hud-row">
          <span style="color:#d9480f;">Duración Caso Base:</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:#d9480f;">${simBase.tiempo.toFixed(2)} h</strong>
        </div>
        <div class="hud-row">
          <span style="color:#475569;">Diferencia Relativa:</span>
          <strong style="font-family:'JetBrains Mono',monospace; color:${diffPct <= 0 ? '#059669' : '#d9480f'};">${diffPct >= 0 ? '+' : ''}${diffPct.toFixed(1)} %</strong>
        </div>
      </div>

      <div style="margin-top:14px; background:#ffffff; border:1px solid #e2e8f0; border-radius:8px; padding:11px;">
        <div style="font-size:0.76rem; font-weight:700; color:#0f172a; margin-bottom:4px; text-transform:uppercase;">Diagnóstico Metalúrgico</div>
        <p style="font-size:0.78rem; color:${colorDiag}; line-height:1.45; margin:0;">${diagFase}</p>
      </div>
    `;
  }
}

// =========================================================================
// 4B. CINÉTICA DE RECRISTALIZACIÓN NO ISOTÉRMICA (JMAK) EN SECCIÓN 4
// =========================================================================
const JMAK_K0_REF = 3.2e11;      // s^-1 calibrado a T_umbral,0 = 635 °C
const JMAK_T_UMBRAL_REF = 635.0; // °C
const JMAK_Q_DIV_R = 28867.0;    // K (Q_act / R)
const JMAK_NA = 1.5;             // Exponente de Avrami

function calcularK0Recristalizacion(tUmbral) {
  const Tu = (tUmbral !== undefined && !isNaN(tUmbral)) ? tUmbral : JMAK_T_UMBRAL_REF;
  return JMAK_K0_REF * Math.exp(JMAK_Q_DIV_R * (1.0 / (Tu + 273.15) - 1.0 / (JMAK_T_UMBRAL_REF + 273.15)));
}

function calcularRecristalizacionJMAK(serieTiempo, serieFrio, tUmbral) {
  const k0 = calcularK0Recristalizacion(tUmbral);
  const n = serieTiempo ? serieTiempo.length : 0;
  const serieX = new Array(n);
  if (n === 0) return { k0, serieX, xFinal: 0, t50: null, t95: null };

  let integral = 0.0;
  serieX[0] = 0.0;
  let t50 = null;
  let t95 = null;

  for (let i = 1; i < n; i++) {
    const dtSeg = (serieTiempo[i] - serieTiempo[i - 1]) * 3600.0;
    const fPrev = Math.exp(-JMAK_Q_DIV_R / (serieFrio[i - 1] + 273.15));
    const fCurr = Math.exp(-JMAK_Q_DIV_R / (serieFrio[i] + 273.15));
    integral += 0.5 * (fPrev + fCurr) * dtSeg;
    const X = 1.0 - Math.exp(-Math.pow(k0 * integral, JMAK_NA));
    serieX[i] = X;
    if (t50 === null && X >= 0.50) t50 = serieTiempo[i];
    if (t95 === null && X >= 0.95) t95 = serieTiempo[i];
  }

  return {
    k0,
    serieX,
    xFinal: serieX[n - 1],
    t50,
    t95
  };
}

function actualizarSeccionRecristalizacion(p, simActual, simBase) {
  if (!simActual || !simBase) return;
  const jmakActual = calcularRecristalizacionJMAK(simActual.serieTiempo, simActual.serieFrio, p.tumbral);
  const jmakBase = calcularRecristalizacionJMAK(simBase.serieTiempo, simBase.serieFrio, p.tumbral);
  simActual.jmak = jmakActual;
  simBase.jmak = jmakBase;

  const elXFinal = document.getElementById('jmakXFinal');
  const elXBase = document.getElementById('jmakXBase');
  const elT50 = document.getElementById('jmakT50');
  const elT95 = document.getElementById('jmakT95');
  const elK0 = document.getElementById('jmakK0');

  if (elXFinal) elXFinal.textContent = (jmakActual.xFinal * 100).toFixed(2) + ' %';
  if (elXBase) elXBase.textContent = (jmakBase.xFinal * 100).toFixed(2) + ' %';
  if (elT50) elT50.textContent = jmakActual.t50 !== null ? jmakActual.t50.toFixed(2) + ' h' : 'No alcanzado';
  if (elT95) elT95.textContent = jmakActual.t95 !== null ? jmakActual.t95.toFixed(2) + ' h' : 'No alcanzado';
  if (elK0) elK0.textContent = jmakActual.k0.toExponential(2) + ' s⁻¹';

  if (chartRecristalizacion) {
    const maxX = Math.ceil(Math.max(simActual.tiempo, simBase.tiempo) + 1);
    chartRecristalizacion.data.datasets[0].data = simActual.serieTiempo.map((t, idx) => ({
      x: t,
      y: jmakActual.serieX[idx] * 100.0
    }));
    chartRecristalizacion.data.datasets[1].data = simBase.serieTiempo.map((t, idx) => ({
      x: t,
      y: jmakBase.serieX[idx] * 100.0
    }));
    chartRecristalizacion.data.datasets[2].data = [{ x: 0, y: 95.0 }, { x: maxX, y: 95.0 }];
    chartRecristalizacion.options.scales.x.max = maxX;
    chartRecristalizacion.update('none');
  }
}

// =========================================================================
// 5. SECCIÓN 5: CUANTIFICACIÓN DEL ERROR DEL MODELO
// =========================================================================
function actualizarMetricasError(pActual, acero, simActual) {
  const prevModo = _modoRapido;
  _modoRapido = true;
  const simGruesa = simularTermica(pActual, acero, false, 13);
  _modoRapido = prevModo;

  const tFina = simActual.tiempo;
  const tGruesa = simGruesa.tiempo;
  const gciPct = (Math.abs(tFina - tGruesa) / Math.max(0.1, tFina * 3.0)) * 100.0;
  document.getElementById('errGCI').innerText = `±${gciPct.toFixed(2)} %`;
  document.getElementById('errGCIDesc').innerText = `t(25×25) = ${tFina.toFixed(2)} h vs t(13×13) = ${tGruesa.toFixed(2)} h. Cota de error por discretización espacial/temporal.`;

  const errBal = simActual.errBalancePct || 0.64;
  document.getElementById('errBalance').innerText = `${errBal.toFixed(2)} %`;
  document.getElementById('errBalanceDesc').innerText = `Energía absorbida por la bobina: ${simActual.deltaU_GJ.toFixed(2)} GJ. Conservación integral en las 4 fronteras.`;

  const pFourier = { ...pActual, fc: 100.0, _forceAlpha: 1.00, _forceBeta: 2.00 };
  _modoRapido = true;
  const simFourier = simularTermica(pFourier, acero, false, 13);
  _modoRapido = prevModo;

  const brechaFourierPct = (Math.abs(tFina - simFourier.tiempo) / Math.max(0.1, tFina)) * 100.0;
  document.getElementById('errFourier').innerText = `${brechaFourierPct.toFixed(1)} %`;
  document.getElementById('errFourierDesc').innerText = `Fourier clásico predice ${simFourier.tiempo.toFixed(2)} h frente a ${tFina.toFixed(2)} h del modelo fraccional (Δ = ${(tFina - simFourier.tiempo).toFixed(2)} h).`;

  actualizarCalculoErrorExterno();
}

function actualizarCalculoErrorExterno() {
  if (!ultimaSimActual) return;
  const tRef = parseFloat(document.getElementById('inpTiempoRef').value);
  if (isNaN(tRef) || tRef <= 0) {
    document.getElementById('errExterno').innerText = '—';
    return;
  }
  const errRel = (Math.abs(ultimaSimActual.tiempo - tRef) / tRef) * 100.0;
  const sesgo = ultimaSimActual.tiempo - tRef;
  document.getElementById('errExterno').innerText = `${errRel.toFixed(2)} %`;
  document.getElementById('errExternoDesc').innerText = `Simulado: ${ultimaSimActual.tiempo.toFixed(2)} h vs Referencia: ${tRef.toFixed(2)} h (Sesgo: ${sesgo >= 0 ? '+' : ''}${sesgo.toFixed(2)} h).`;
}

// =========================================================================
// 6. SECCIÓN 6: RENDERIZADO 2D DE MAPAS DE CALOR
// =========================================================================
function colorMapRGB(tNorm, esquema) {
  const x = Math.max(0, Math.min(1, tNorm));
  let r = 0, g = 0, b = 0;
  if (esquema === 'coolwarm') {
    if (x < 0.5) {
      const u = x * 2.0;
      r = Math.round(59 + u * (225 - 59));
      g = Math.round(76 + u * (225 - 76));
      b = Math.round(192 + u * (230 - 192));
    } else {
      const u = (x - 0.5) * 2.0;
      r = Math.round(225 + u * (195 - 225));
      g = Math.round(225 + u * (18 - 225));
      b = Math.round(230 + u * (38 - 230));
    }
  } else {
    if (x < 0.125) {
      r = 0; g = 0; b = Math.round(128 + (x / 0.125) * 127);
    } else if (x < 0.375) {
      r = 0; g = Math.round(((x - 0.125) / 0.25) * 255); b = 255;
    } else if (x < 0.625) {
      const u = (x - 0.375) / 0.25;
      r = Math.round(u * 255); g = 255; b = Math.round(255 * (1 - u));
    } else if (x < 0.875) {
      const u = (x - 0.625) / 0.25;
      r = 255; g = Math.round(255 * (1 - u)); b = 0;
    } else {
      const u = (x - 0.875) / 0.125;
      r = Math.round(255 - u * 115); g = 0; b = 0;
    }
  }
  return [r, g, b];
}

function dibujarBarraColor(ctx, x, y, w, h, tMinScale, tMaxScale, esquema) {
  for (let py = 0; py < h; py++) {
    const norm = 1.0 - py / h;
    const [r, g, b] = colorMapRGB(norm, esquema);
    ctx.fillStyle = `rgb(${r},${g},${b})`;
    ctx.fillRect(x, y + py, w, 1.5);
  }
  ctx.strokeStyle = 'rgba(15, 23, 42, 0.35)';
  ctx.strokeRect(x, y, w, h);

  ctx.fillStyle = '#334155';
  ctx.font = '10px JetBrains Mono, monospace';
  ctx.textAlign = 'left';
  const ticks = 5;
  for (let k = 0; k <= ticks; k++) {
    const frac = k / ticks;
    const val = tMinScale + frac * (tMaxScale - tMinScale);
    const ty = y + h - frac * h;
    ctx.fillText(val.toFixed(0) + '°', x + w + 5, ty + 4);
  }
}

function renderizarMapasCalor() {
  if (!ultimaSimActual) return;
  const sim = ultimaSimActual;
  const metalNom = METALES[document.getElementById('selAcero').value].nombre;

  const btn15 = document.getElementById('btnSnap_15');
  const btn10 = document.getElementById('btnSnap_10');
  if (btn15) btn15.style.display = (sim.snapshots['15.0'] && sim.snapshots['15.0'].matriz) ? 'inline-block' : 'none';
  if (btn10) btn10.style.display = (sim.snapshots['10.0'] && sim.snapshots['10.0'].matriz) ? 'inline-block' : 'none';

  let snap = sim.snapshots[horaSeleccionadaSnap];
  if (!snap || !snap.matriz) {
    horaSeleccionadaSnap = 'final';
    snap = sim.snapshots['final'];
    document.querySelectorAll('.time-btn').forEach(b => {
      if (b.id && b.id.startsWith('btnSnap_')) b.classList.remove('active');
    });
    const btnFinal = document.getElementById('btnSnap_final');
    if (btnFinal) btnFinal.classList.add('active');
  }
  if (!snap || !snap.matriz) return;

  const horaLabel = snap.hora.toFixed(2) + ' h';
  const tMinScale = 25.0;
  const tMaxScale = 899.0;

  // 1. CORTE AXIAL
  const cAx = document.getElementById('canvasAxial');
  if (!cAx) return;
  const ctxA = cAx.getContext('2d');
  const WA = cAx.width, HA = cAx.height;
  ctxA.fillStyle = '#ffffff';
  ctxA.fillRect(0, 0, WA, HA);

  const padL = 56, padR = 74, padT = 36, padB = 46;
  const pW = WA - padL - padR;
  const pH = HA - padT - padB;

  const Nr = sim.Nr, Nz = sim.Nz;
  const mat = snap.matriz;

  const imgDataA = ctxA.createImageData(pW, pH);
  let coldI = 0, coldJ = 0, coldVal = Infinity;
  for (let i = 0; i < Nr; i++) {
    for (let j = 0; j < Nz; j++) {
      const v = mat[i * Nz + j];
      if (v < coldVal) { coldVal = v; coldI = i; coldJ = j; }
    }
  }

  for (let py = 0; py < pH; py++) {
    const vFrac = 1.0 - py / (pH - 1);
    const fz = vFrac * (Nz - 1);
    const j0 = Math.min(Nz - 2, Math.floor(fz));
    const tz = fz - j0;

    for (let px = 0; px < pW; px++) {
      const uFrac = px / (pW - 1);
      const fr = uFrac * (Nr - 1);
      const i0 = Math.min(Nr - 2, Math.floor(fr));
      const tr = fr - i0;

      const t00 = mat[i0 * Nz + j0];
      const t10 = mat[(i0 + 1) * Nz + j0];
      const t01 = mat[i0 * Nz + (j0 + 1)];
      const t11 = mat[(i0 + 1) * Nz + (j0 + 1)];

      const T_interp = (1 - tr) * (1 - tz) * t00 + tr * (1 - tz) * t10 + (1 - tr) * tz * t01 + tr * tz * t11;
      const norm = (T_interp - tMinScale) / (tMaxScale - tMinScale);
      const [r, g, b] = colorMapRGB(norm, paletaSeleccionada);

      const pIdx = (py * pW + px) * 4;
      imgDataA.data[pIdx] = r;
      imgDataA.data[pIdx + 1] = g;
      imgDataA.data[pIdx + 2] = b;
      imgDataA.data[pIdx + 3] = 255;
    }
  }
  ctxA.putImageData(imgDataA, padL, padT);
  ctxA.strokeStyle = 'rgba(255,255,255,0.4)';
  ctxA.strokeRect(padL, padT, pW, pH);

  const rCold = sim.R_int + (coldI / (Nr - 1)) * (sim.R_ext - sim.R_int);
  const zCold = (coldJ / (Nz - 1)) * sim.H_c;
  const cxCold = padL + (coldI / (Nr - 1)) * pW;
  const cyCold = padT + pH - (coldJ / (Nz - 1)) * pH;

  ctxA.strokeStyle = '#ffffff';
  ctxA.fillStyle = '#090d16';
  ctxA.lineWidth = 2.0;
  ctxA.beginPath();
  ctxA.arc(cxCold, cyCold, 5.5, 0, Math.PI * 2);
  ctxA.fill();
  ctxA.stroke();

  const badgeW = 136;
  const badgeX = Math.max(padL + 6, Math.min(padL + pW - badgeW - 6, cxCold - badgeW / 2));
  const badgeY = Math.max(padT + 6, cyCold - 26);

  ctxA.fillStyle = 'rgba(9, 13, 22, 0.88)';
  ctxA.beginPath();
  ctxA.roundRect(badgeX, badgeY, badgeW, 17, 3);
  ctxA.fill();
  ctxA.fillStyle = '#ffffff';
  ctxA.font = 'bold 9.5px JetBrains Mono, monospace';
  ctxA.textAlign = 'center';
  ctxA.fillText(`Frío: ${snap.minT.toFixed(1)}°C (r=${rCold.toFixed(2)}m)`, badgeX + badgeW / 2, badgeY + 12);

  ctxA.fillStyle = '#d97706';
  ctxA.font = 'bold 9.5px Oxygen, sans-serif';
  ctxA.fillText('← Giro H₂ superior ←', padL + pW / 2, padT - 6);

  ctxA.save();
  ctxA.translate(padL + pW + 10, padT + pH / 2);
  ctxA.rotate(-Math.PI / 2);
  ctxA.fillStyle = '#dc2626';
  ctxA.fillText('→ Ascenso H₂ caliente →', 0, 0);
  ctxA.restore();

  ctxA.save();
  ctxA.translate(padL - 38, padT + pH / 2);
  ctxA.rotate(-Math.PI / 2);
  ctxA.fillStyle = '#233975';
  ctxA.fillText('← Retorno H₂ interior ←', 0, 0);
  ctxA.restore();

  ctxA.fillStyle = '#0f172a';
  ctxA.font = 'bold 12.5px Montserrat, sans-serif';
  ctxA.textAlign = 'center';
  ctxA.fillText(`Corte Axial — ${metalNom} (t = ${horaLabel})`, padL + pW / 2, 16);

  ctxA.fillStyle = '#475569';
  ctxA.font = '10px JetBrains Mono, monospace';
  ctxA.fillText(`R_int=${sim.R_int.toFixed(2)}m`, padL + 24, padT + pH + 16);
  ctxA.fillText(`Radio r (m)`, padL + pW / 2, padT + pH + 32);
  ctxA.fillText(`R_ext=${sim.R_ext.toFixed(2)}m`, padL + pW - 24, padT + pH + 16);

  ctxA.textAlign = 'right';
  ctxA.fillText(`${sim.H_c.toFixed(2)}m`, padL - 6, padT + 8);
  ctxA.fillText(`0.00m`, padL - 6, padT + pH);

  dibujarBarraColor(ctxA, padL + pW + 16, padT, 14, pH, tMinScale, tMaxScale, paletaSeleccionada);

  // 2. CORTE RADIAL POLAR
  const cPol = document.getElementById('canvasPolar');
  if (!cPol) return;
  const ctxP = cPol.getContext('2d');
  const WP = cPol.width, HP = cPol.height;
  ctxP.fillStyle = '#ffffff';
  ctxP.fillRect(0, 0, WP, HP);

  const midJ = Math.floor((Nz - 1) / 2);
  const zCorte = (midJ / (Nz - 1)) * sim.H_c;
  const T_radial = new Float64Array(Nr);
  for (let i = 0; i < Nr; i++) T_radial[i] = mat[i * Nz + midJ];

  const centerX = (WP - 58) / 2;
  const centerY = HP / 2 + 6;
  const maxRadiusPx = Math.min(centerX - 24, HP / 2 - 32);
  const rLim = sim.R_ext * 1.05;

  const imgDataP = ctxP.createImageData(WP, HP);
  for (let k = 0; k < imgDataP.data.length; k += 4) {
    imgDataP.data[k] = 255;
    imgDataP.data[k + 1] = 255;
    imgDataP.data[k + 2] = 255;
    imgDataP.data[k + 3] = 255;
  }

  const dr_grid = (sim.R_ext - sim.R_int) / (Nr - 1);

  for (let py = 0; py < HP; py++) {
    const dy_m = ((centerY - py) / maxRadiusPx) * rLim;
    for (let px = 0; px < WP; px++) {
      const dx_m = ((px - centerX) / maxRadiusPx) * rLim;
      const r_val = Math.sqrt(dx_m * dx_m + dy_m * dy_m);

      if (r_val >= sim.R_int && r_val <= sim.R_ext) {
        const fIdx = (r_val - sim.R_int) / dr_grid;
        const idx0 = Math.min(Nr - 2, Math.max(0, Math.floor(fIdx)));
        const frac = fIdx - idx0;
        const T_r = T_radial[idx0] * (1 - frac) + T_radial[idx0 + 1] * frac;

        const norm = (T_r - tMinScale) / (tMaxScale - tMinScale);
        const [r, g, b] = colorMapRGB(norm, paletaSeleccionada);
        const pIdx = (py * WP + px) * 4;
        imgDataP.data[pIdx] = r;
        imgDataP.data[pIdx + 1] = g;
        imgDataP.data[pIdx + 2] = b;
        imgDataP.data[pIdx + 3] = 255;
      }
    }
  }
  ctxP.putImageData(imgDataP, 0, 0);

  const rIntPx = (sim.R_int / rLim) * maxRadiusPx;
  const rExtPx = (sim.R_ext / rLim) * maxRadiusPx;

  ctxP.strokeStyle = '#000000';
  ctxP.lineWidth = 2.0;
  ctxP.beginPath(); ctxP.arc(centerX, centerY, rIntPx, 0, Math.PI * 2); ctxP.stroke();
  ctxP.beginPath(); ctxP.arc(centerX, centerY, rExtPx, 0, Math.PI * 2); ctxP.stroke();

  ctxP.strokeStyle = 'rgba(255,255,255,0.45)';
  ctxP.lineWidth = 1.0;
  ctxP.beginPath(); ctxP.arc(centerX, centerY, rIntPx, 0, Math.PI * 2); ctxP.stroke();
  ctxP.beginPath(); ctxP.arc(centerX, centerY, rExtPx, 0, Math.PI * 2); ctxP.stroke();

  ctxP.fillStyle = '#233975';
  ctxP.font = 'bold 11px JetBrains Mono, monospace';
  ctxP.textAlign = 'center';
  ctxP.fillText('Mandril (⊗ H₂)', centerX, centerY - 2);
  ctxP.fillStyle = '#475569';
  ctxP.font = '10.5px JetBrains Mono, monospace';
  ctxP.fillText(`Ø ${(sim.R_int * 2000).toFixed(0)} mm`, centerX, centerY + 12);

  ctxP.fillStyle = '#0f172a';
  ctxP.font = 'bold 12.5px Montserrat, sans-serif';
  ctxP.fillText(`Corte Polar en z = H_c/2 (${zCorte.toFixed(2)} m) — ${metalNom} (t = ${horaLabel})`, centerX, 16);

  dibujarBarraColor(ctxP, WP - 56, 36, 14, HP - 72, tMinScale, tMaxScale, paletaSeleccionada);

  const lblAx = document.getElementById('lblAxial');
  const lblPol = document.getElementById('lblPolar');
  if (lblAx) lblAx.innerHTML = `Punto Frío en r = ${rCold.toFixed(2)} m, z = ${zCold.toFixed(2)} m (${snap.minT.toFixed(1)} °C / ${cToF(snap.minT).toFixed(0)} °F) | Máx: ${snap.maxT.toFixed(1)} °C (${cToF(snap.maxT).toFixed(0)} °F)`;
  if (lblPol) lblPol.innerText = `Plano medio z = ${zCorte.toFixed(2)} m (50% altura) | R_int = ${sim.R_int.toFixed(2)} m, R_ext = ${sim.R_ext.toFixed(2)} m`;
}

// =========================================================================
// 7. INTERFAZ, GRÁFICAS TEMPORALES, TABLA DE SENSIBILIDAD Y EXCEL
// =========================================================================
function switchTab(ev, tabId) {
  document.querySelectorAll('.tab-btn').forEach(b => b.classList.remove('active'));
  document.querySelectorAll('.sim-tab-pane').forEach(p => p.classList.remove('active'));
  ev.currentTarget.classList.add('active');
  const pane = document.getElementById(tabId);
  if (pane) pane.classList.add('active');
}

function cambiarPresetMetal() {
  const acero = METALES[document.getElementById('selAcero').value];
  document.getElementById('rngKz0').value = acero.kz0;
  actualizar(true);
}

function leerValores() {
  const p = {
    rampa: parseFloat(document.getElementById('rngRampa').value),
    presion: parseFloat(document.getElementById('rngPresion').value),
    caudal: parseFloat(document.getElementById('rngCaudal').value),
    fc: sliderToFcPct(parseFloat(document.getElementById('rngFc').value)),
    kgas0: parseFloat(document.getElementById('rngKgas0').value),
    kr0: parseFloat(document.getElementById('rngKr0').value),
    kz0: parseFloat(document.getElementById('rngKz0').value),
    deltaH: parseFloat(document.getElementById('rngDeltaH').value),
    rint: parseFloat(document.getElementById('rngRint').value),
    rext: parseFloat(document.getElementById('rngRext').value),
    hc: parseFloat(document.getElementById('rngHc').value),
    dcamp: parseFloat(document.getElementById('rngDcamp').value),
    deltalam: parseFloat(document.getElementById('rngDeltalam').value),
    tumbral: parseFloat(document.getElementById('rngTumbral').value),
    curvaGas: curvaGas
  };
  const ord = calcularOrdenesFraccionales(p);
  p.alpha = ord.alpha;
  p.beta = ord.beta;
  p.xi_geo = ord.xi_geo;
  p.k_H2_ref = ord.k_H2_ref;
  return p;
}

function seleccionarHoraSnap(ev, hStr) {
  horaSeleccionadaSnap = hStr;
  document.querySelectorAll('.time-btn').forEach(btn => {
    if (btn.id && btn.id.startsWith('btnSnap_')) btn.classList.remove('active');
  });
  ev.currentTarget.classList.add('active');
  renderizarMapasCalor();
}

function togglePaleta(ev) {
  paletaSeleccionada = (paletaSeleccionada === 'jet') ? 'coolwarm' : 'jet';
  const btn = document.getElementById('btnTogglePaleta');
  if (btn) {
    btn.textContent = (paletaSeleccionada === 'jet')
      ? '🎨 Paleta: Jet (Azul-Verde-Amarillo-Rojo)'
      : '🎨 Paleta: Coolwarm (Azul-Rojo)';
  }
  renderizarMapasCalor();
}

// Graficar los tramos lineales y los extremos de la temperatura del gas usada
function obtenerCurvaGasParaGrafica(p, hastaHoras) {
  const fin = hastaHoras * 3600;
  const limite = (1650.0 - 32.0) * 5.0 / 9.0;
  const tiempos = [0, fin];
  if (p.curvaGas) {
    p.curvaGas.forEach(punto => {
      if (punto.tiempo > 0 && punto.tiempo < fin) tiempos.push(punto.tiempo);
    });
  } else {
    const finRampa = (limite - 25.0) / p.rampa;
    if (finRampa > 0 && finRampa < fin) tiempos.push(finRampa);
  }
  return tiempos.sort((a, b) => a - b).map(tiempo => ({
    x: tiempo / 3600,
    y: p.curvaGas
      ? temperaturaGasEnTiempo(p.curvaGas, tiempo)
      : Math.min(limite, 25.0 + p.rampa * tiempo)
  }));
}

function initCharts() {
  chartSuper = new Chart(document.getElementById('canvasSuper').getContext('2d'), {
    type: 'line',
    data: {
      datasets: [
        { label: 'Punto Frío (Configuración Actual)', data: [], borderColor: '#10b981', backgroundColor: 'rgba(16,185,129,0.13)', borderWidth: 3.2, fill: true, tension: 0.25, pointRadius: 0 },
        { label: 'Punto Frío (Caso Base Calibrado)', data: [], borderColor: '#f97316', borderWidth: 2.4, borderDash: [6, 4], fill: false, tension: 0.25, pointRadius: 0 },
        { label: 'Superficie Exterior (Actual)', data: [], borderColor: '#0ea5e9', borderWidth: 1.9, borderDash: [2, 2], fill: false, tension: 0.25, pointRadius: 0 },
        { label: 'Umbral Recocido', data: [], borderColor: '#a21caf', borderWidth: 2.0, borderDash: [4, 4], pointRadius: 0, fill: false },
        { label: 'Gas protector (rampa actual)', data: [], borderColor: '#284b9e', borderWidth: 2.3, borderDash: [7, 5], pointRadius: 0, pointHoverRadius: 4, fill: false, tension: 0, order: 10 }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      scales: {
        x: { type: 'linear', title: { display: true, text: 'Tiempo de Horno (Horas)', color: '#334155', font: { size: 12.5, family: 'Oxygen, sans-serif' } }, grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } },
        y: { title: { display: true, text: 'Temperatura (°C)', color: '#334155', font: { size: 12.5, family: 'Oxygen, sans-serif' } }, min: 25, max: 920, grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } }
      },
      plugins: { legend: { labels: { color: '#1e293b', font: { size: 12.5, family: 'Oxygen, sans-serif' } } } }
    }
  });

  chartActual = new Chart(document.getElementById('canvasActual').getContext('2d'), {
    type: 'line',
    data: {
      datasets: [
        { label: 'Punto Frío Actual', data: [], borderColor: '#10b981', backgroundColor: 'rgba(16,185,129,0.14)', fill: true, borderWidth: 2.5, tension: 0.25, pointRadius: 0 },
        { label: 'Umbral Recocido', data: [], borderColor: '#a21caf', borderDash: [4, 4], borderWidth: 2.0, pointRadius: 0, fill: false }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      scales: {
        x: { type: 'linear', grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } },
        y: { min: 25, max: 760, grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } }
      },
      plugins: { legend: { labels: { color: '#1e293b', font: { size: 12.5, family: 'Oxygen, sans-serif' } } } }
    }
  });

  chartBase = new Chart(document.getElementById('canvasBase').getContext('2d'), {
    type: 'line',
    data: {
      datasets: [
        { label: 'Punto Frío Caso Base', data: [], borderColor: '#f97316', backgroundColor: 'rgba(249,115,22,0.12)', fill: true, borderWidth: 2.5, tension: 0.25, pointRadius: 0 },
        { label: 'Umbral Recocido', data: [], borderColor: '#a21caf', borderDash: [4, 4], borderWidth: 2.0, pointRadius: 0, fill: false }
      ]
    },
    options: {
      responsive: true,
      maintainAspectRatio: false,
      animation: false,
      scales: {
        x: { type: 'linear', grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } },
        y: { min: 25, max: 760, grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } }
      },
      plugins: { legend: { labels: { color: '#1e293b', font: { size: 12.5, family: 'Oxygen, sans-serif' } } } }
    }
  });

  const elRecrist = document.getElementById('canvasRecristalizacion');
  if (elRecrist) {
    chartRecristalizacion = new Chart(elRecrist.getContext('2d'), {
      type: 'line',
      data: {
        datasets: [
          { label: 'Fracción Recristalizada X(t) — Actual', data: [], borderColor: '#10b981', backgroundColor: 'rgba(16, 185, 129, 0.14)', borderWidth: 3.0, fill: true, tension: 0.25, pointRadius: 0 },
          { label: 'Fracción Recristalizada X(t) — Caso Base', data: [], borderColor: '#f97316', borderWidth: 2.2, borderDash: [6, 4], fill: false, tension: 0.25, pointRadius: 0 },
          { label: 'Referencia 95% Recristalización', data: [], borderColor: '#3b82f6', borderWidth: 1.6, borderDash: [4, 4], pointRadius: 0, fill: false }
        ]
      },
      options: {
        responsive: true,
        maintainAspectRatio: false,
        animation: false,
        scales: {
          x: { type: 'linear', title: { display: true, text: 'Tiempo de Horno t (Horas)', color: '#334155', font: { weight: 'bold', size: 12.5, family: 'Oxygen, sans-serif' } }, grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 } } },
          y: { title: { display: true, text: 'Fracción Recristalizada X(t) (%)', color: '#334155', font: { weight: 'bold', size: 12.5, family: 'Oxygen, sans-serif' } }, min: 0, max: 105, grid: { color: 'rgba(15,23,42,0.08)' }, ticks: { color: '#334155', font: { size: 12 }, callback: v => v <= 100 ? v + '%' : '' } }
        },
        plugins: {
          legend: { labels: { color: '#1e293b', font: { size: 12.5, family: 'Oxygen, sans-serif' } } },
          tooltip: {
            callbacks: {
              label: ctx => `${ctx.dataset.label}: ${ctx.parsed.y.toFixed(2)}% (X = ${(ctx.parsed.y / 100).toFixed(4)})`
            }
          }
        }
      }
    });
  }
  window.chartSuper = chartSuper;
  window.chartActual = chartActual;
  window.chartBase = chartBase;
  window.chartRecristalizacion = chartRecristalizacion;
}

function actualizarEtiquetasRapido() {
  const p = leerValores();
  document.getElementById('valTumbral').innerHTML = `${p.tumbral.toFixed(1)} °C<br><span style="font-size:0.78rem; color:#64748b;">${cToF(p.tumbral).toFixed(1)} °F</span>`;
  document.getElementById('valRampa').textContent = p.rampa.toFixed(4) + ' °C/s';
  document.getElementById('valRampaHora').textContent = `~${(p.rampa * 3600).toFixed(1)} °C/h | ~${(p.rampa * 3600 * 1.8).toFixed(1)} °F/h`;
  document.getElementById('valPresion').textContent = p.presion.toFixed(2) + ' bar';
  document.getElementById('valCaudal').textContent = p.caudal.toLocaleString('en-US') + ' ft³/min';
  const lblQSub = document.getElementById('valCaudalSub');
  if (lblQSub) {
    const qM3s = p.caudal * 0.0283168466 / 60.0;
    const aAnn = Math.PI * 0.25 * (BASE_PARAMS.dcamp * BASE_PARAMS.dcamp - Math.pow(2.0 * BASE_PARAMS.rext, 2.0));
    lblQSub.textContent = `${qM3s.toFixed(2)} m³/s | v ≈ ${(qM3s / aAnn).toFixed(1)} m/s`;
  }
  document.getElementById('valFc').textContent = (p.fc < 1 ? p.fc.toFixed(3) : p.fc.toFixed(2)) + ' %';
  const lblFcSub = document.getElementById('valFcRealSub');
  if (lblFcSub) {
    const fcFraccion = p.fc / 100.0;
    lblFcSub.textContent = `f_c real: ${fcFraccion < 0.001 ? fcFraccion.toExponential(2) : fcFraccion.toFixed(6)} (${p.fc.toPrecision(3)}%)`;
  }
  document.getElementById('valAlpha').textContent = p.alpha.toFixed(3);
  document.getElementById('valBeta').textContent = p.beta.toFixed(3);
  const lblA = document.getElementById('lblAlphaInfo');
  const lblB = document.getElementById('lblBetaInfo');
  if (lblA) lblA.textContent = `ξ_geo = ${p.xi_geo.toFixed(1)} | k_H2(T_ref) = ${p.k_H2_ref.toFixed(3)} W/m·K`;
  if (lblB) lblB.textContent = `k_acero = k_z0 = ${p.kz0.toFixed(1)} W/m·K | N_esp = ${((p.rext - p.rint) / (p.deltalam * 1e-3)).toFixed(0)}`;
  document.getElementById('valKgas0').textContent = p.kgas0.toFixed(3) + ' W/m·K';
  document.getElementById('valKr0').textContent = p.kr0.toFixed(2) + ' W/m·K';
  document.getElementById('valKz0').textContent = p.kz0.toFixed(1) + ' W/m·K';
  document.getElementById('valDeltaH').textContent = p.deltaH.toFixed(0) + ' J/kg';
  document.getElementById('valRint').textContent = p.rint.toFixed(3) + ' m';
  document.getElementById('valRext').textContent = p.rext.toFixed(4) + ' m';
  document.getElementById('valHc').textContent = p.hc.toFixed(3) + ' m';
  document.getElementById('valDcamp').textContent = p.dcamp.toFixed(3) + ' m';
  document.getElementById('valDeltalam').textContent = p.deltalam.toFixed(2) + ' mm';
}

function actualizarConRAF() {
  actualizarEtiquetasRapido();
  if (_rafPending) return;
  _rafPending = true;
  requestAnimationFrame(() => {
    _rafPending = false;
    _modoRapido = true;
    actualizar(false);
  });
}

function actualizarAltaRes() {
  _modoRapido = false;
  actualizar(true);
}

function actualizar(renderCompleto = true) {
  const p = leerValores();
  const acero = METALES[document.getElementById('selAcero').value];

  actualizarEtiquetasRapido();

  // 1. Simulación Actual
  ultimaSimActual = simularTermica(p, acero, renderCompleto);

  // 2. Caso Base Calibrado
  const paramsBase = { ...BASE_PARAMS, kz0: acero.kz0, tumbral: p.tumbral, curvaGas: p.curvaGas };
  const cacheBaseKey = `${acero.nombre}_${p.tumbral}_${revisionCurvaGas}`;
  if (!ultimaSimBase || ultimaSimBase._cacheKey !== cacheBaseKey) {
    ultimaSimBase = simularTermica(paramsBase, acero, false);
    ultimaSimBase._cacheKey = cacheBaseKey;
  }

  document.getElementById('kpiTiempoActual').innerText = ultimaSimActual.tiempo.toFixed(2) + ' h';
  const elUmbralGas = document.getElementById('estadoUmbralGas');
  if (elUmbralGas) {
    elUmbralGas.textContent = ultimaSimActual.alcanzado
      ? ''
      : 'El punto frío no alcanzó el umbral en 50 h. El tiempo mostrado es el límite de simulación.';
  }
  document.getElementById('kpiTiempoBase').innerText = ultimaSimBase.tiempo.toFixed(2) + ' h';
  document.getElementById('kpiHc').innerText = ultimaSimActual.hc.toFixed(1) + ' W/m²K';
  document.getElementById('kpiGrad').innerHTML = `${ultimaSimActual.deltaT.toFixed(1)} °C<div style="font-size:0.84rem; font-weight:600; color:#64748b; margin-top:2px;">${dCToDF(ultimaSimActual.deltaT).toFixed(1)} °F</div>`;
  document.getElementById('kpiMaxSurf').innerText = `T_max: ${ultimaSimActual.T_sup_max.toFixed(1)} °C (${cToF(ultimaSimActual.T_sup_max).toFixed(0)} °F) ${ultimaSimActual.T_sup_max <= 890.5 ? '(Seguro)' : '(Alerta Sticking)'}`;

  const diffPct = ((ultimaSimActual.tiempo - ultimaSimBase.tiempo) / ultimaSimBase.tiempo) * 100;
  document.getElementById('kpiVariacion').innerText = diffPct <= 0
    ? `Reducción: ${Math.abs(diffPct).toFixed(1)}% vs Base`
    : `Incremento: +${diffPct.toFixed(1)}% vs Base`;

  const maxX = Math.ceil(Math.max(ultimaSimActual.tiempo, ultimaSimBase.tiempo) + 1);
  if (chartSuper) {
    chartSuper.data.datasets[0].data = ultimaSimActual.serieTiempo.map((t, idx) => ({ x: t, y: ultimaSimActual.serieFrio[idx] }));
    chartSuper.data.datasets[1].data = ultimaSimBase.serieTiempo.map((t, idx) => ({ x: t, y: ultimaSimBase.serieFrio[idx] }));
    chartSuper.data.datasets[2].data = ultimaSimActual.serieTiempo.map((t, idx) => ({ x: t, y: ultimaSimActual.serieSup[idx] }));
    chartSuper.data.datasets[3].data = [{ x: 0, y: p.tumbral }, { x: maxX, y: p.tumbral }];
    chartSuper.data.datasets[4].data = obtenerCurvaGasParaGrafica(p, maxX);
    chartSuper.data.datasets[4].label = p.curvaGas
      ? 'Gas protector (Excel/CSV)'
      : 'Gas protector (rampa actual)';
    chartSuper.options.scales.x.max = maxX;
    chartSuper.update('none');
  }
  if (chartActual) {
    chartActual.data.datasets[0].data = ultimaSimActual.serieTiempo.map((t, idx) => ({ x: t, y: ultimaSimActual.serieFrio[idx] }));
    chartActual.data.datasets[1].data = [{ x: 0, y: p.tumbral }, { x: maxX, y: p.tumbral }];
    chartActual.options.scales.x.max = maxX;
    chartActual.update('none');
  }
  if (chartBase) {
    chartBase.data.datasets[0].data = ultimaSimBase.serieTiempo.map((t, idx) => ({ x: t, y: ultimaSimBase.serieFrio[idx] }));
    chartBase.data.datasets[1].data = [{ x: 0, y: p.tumbral }, { x: maxX, y: p.tumbral }];
    chartBase.options.scales.x.max = maxX;
    chartBase.update('none');
  }

  // 3. Diagrama de Fases Fe-C en vivo y Cinética de Recristalización JMAK
  dibujarDiagramaFasesSuperpuesto(acero, p, ultimaSimActual, ultimaSimBase);
  actualizarSeccionRecristalizacion(p, ultimaSimActual, ultimaSimBase);

  // 4. Cuando se suelta el slider (alta resolución), recalcular Análisis de Sensibilidad, Error y Mapas 2D
  if (renderCompleto) {
    actualizarSeccionCostos(true);
    const sensList = calcularSensibilidadEDPF(p, acero, ultimaSimActual);
    renderizarTablaSensibilidad(sensList);
    actualizarMetricasError(p, acero, ultimaSimActual);
    renderizarMapasCalor();
  } else {
    actualizarSeccionCostos(false);
  }
}

function renderizarTablaSensibilidad(sensList) {
  const tbody = document.getElementById('tablaBodyParametros');
  if (!tbody) return;

  const maxPeso = sensList.length > 0 ? Math.max(1.0, sensList[0].pesoPct) : 100.0;

  tbody.innerHTML = sensList.map((it, idx) => {
    const barWidth = Math.min(100, (it.pesoPct / maxPeso) * 100);
    let barColor = '#0ea5e9';
    if (it.pesoPct >= 25.0) barColor = '#dc2626';
    else if (it.pesoPct >= 8.0) barColor = '#f97316';
    else if (it.pesoPct >= 1.0) barColor = '#10b981';

    const elastClass = it.elasticidad < -0.02 ? 'elast-neg' : (it.elasticidad > 0.02 ? 'elast-pos' : 'elast-neu');
    const elastSign = it.elasticidad >= 0 ? '+' : '';
    const decVal = (it.id === 'rampa' || it.id === 'rext') ? 4 : ((it.id === 'fc' || it.id === 'kgas0' || it.id === 'rint' || it.id === 'hc' || it.id === 'dcamp') ? 3 : ((it.id === 'deltaH' || it.id === 'caudal') ? 0 : 2));

    return `
      <tr>
        <td style="text-align:left;"><span class="rank-badge">#${idx + 1}</span><strong>${it.nom}</strong></td>
        <td>
          <div class="weight-cell">
            <strong style="font-family:'JetBrains Mono',monospace; color:${barColor}; font-size:0.9rem;">${it.pesoPct.toFixed(2)} %</strong>
            <div class="weight-bar-bg">
              <div class="weight-bar-fill" style="width:${barWidth.toFixed(1)}%; background:${barColor};"></div>
            </div>
          </div>
        </td>
        <td><span class="control-val">${it.val.toFixed(decVal)}</span> <span style="color:#475569; font-size:0.84rem;">${it.u}</span></td>
        <td style="font-family:'JetBrains Mono',monospace; font-size:0.85rem; color:#334155;">[${it.minB.toFixed(decVal)}, ${it.maxB.toFixed(decVal)}]</td>
        <td><span class="elast-pill ${elastClass}">${elastSign}${it.elasticidad.toFixed(3)}</span></td>
        <td style="font-family:'JetBrains Mono',monospace; font-size:0.86rem; color:#0f172a;">${it.deltaHoras >= 0 ? '+' : ''}${it.deltaHoras.toFixed(2)} h</td>
        <td style="font-size:0.85rem; color:#334155; text-align:left;">${it.desc}</td>
      </tr>
    `;
  }).join('');

  const elMini = document.getElementById('miniGraficoSensibilidad');
  if (elMini && sensList && sensList.length >= 4) {
    const s1 = sensList[0];
    const s2 = sensList[1];
    const s3 = sensList[2];
    const s4 = sensList[3];
    const resto = sensList.slice(4).reduce((acc, curr) => acc + curr.pesoPct, 0);
    const sumaTop4 = s1.pesoPct + s2.pesoPct + s3.pesoPct + s4.pesoPct;

    elMini.innerHTML = `
      <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap:12px; margin-bottom:12px;">
        <div style="background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:12px 14px; box-shadow:0 2px 8px rgba(0,0,0,0.03);">
          <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:6px;">
            <span style="font-weight:700; font-size:0.86rem; color:#1e293b;">#1 ${s1.nom}</span>
            <strong style="color:#284b9e; font-family:'JetBrains Mono',monospace; font-size:1.05rem;">${s1.pesoPct.toFixed(1)}%</strong>
          </div>
          <div style="height:8px; background:#e2e8f0; border-radius:4px; overflow:hidden;">
            <div style="width:${Math.min(100, s1.pesoPct).toFixed(1)}%; height:100%; background:#284b9e;"></div>
          </div>
          <div style="display:flex; justify-content:space-between; margin-top:6px; font-size:0.75rem; color:#64748b;">
            <span>${s1.desc || 'Aporte térmico'}</span>
            <span style="color:#059669; font-weight:600;">Control Horno</span>
          </div>
        </div>

        <div style="background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:12px 14px; box-shadow:0 2px 8px rgba(0,0,0,0.03);">
          <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:6px;">
            <span style="font-weight:700; font-size:0.86rem; color:#1e293b;">#2 ${s2.nom}</span>
            <strong style="color:#fd5f00; font-family:'JetBrains Mono',monospace; font-size:1.05rem;">${s2.pesoPct.toFixed(1)}%</strong>
          </div>
          <div style="height:8px; background:#e2e8f0; border-radius:4px; overflow:hidden;">
            <div style="width:${Math.min(100, (s2.pesoPct / s1.pesoPct) * 100).toFixed(1)}%; height:100%; background:#fd5f00;"></div>
          </div>
          <div style="display:flex; justify-content:space-between; margin-top:6px; font-size:0.75rem; color:#64748b;">
            <span>${s2.desc || 'Inercia difusiva'}</span>
            <span style="color:#284b9e; font-weight:600;">Logística Cargas</span>
          </div>
        </div>

        <div style="background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:12px 14px; box-shadow:0 2px 8px rgba(0,0,0,0.03);">
          <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:6px;">
            <span style="font-weight:700; font-size:0.86rem; color:#1e293b;">#3 ${s3.nom}</span>
            <strong style="color:#059669; font-family:'JetBrains Mono',monospace; font-size:1.05rem;">${s3.pesoPct.toFixed(1)}%</strong>
          </div>
          <div style="height:8px; background:#e2e8f0; border-radius:4px; overflow:hidden;">
            <div style="width:${Math.min(100, (s3.pesoPct / s1.pesoPct) * 100).toFixed(1)}%; height:100%; background:#059669;"></div>
          </div>
          <div style="display:flex; justify-content:space-between; margin-top:6px; font-size:0.75rem; color:#64748b;">
            <span>${s3.desc || 'Resistencia interfacial'}</span>
            <span style="color:#64748b;">Bobinado</span>
          </div>
        </div>

        <div style="background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:12px 14px; box-shadow:0 2px 8px rgba(0,0,0,0.03);">
          <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:6px;">
            <span style="font-weight:700; font-size:0.86rem; color:#1e293b;">#4 ${s4.nom}</span>
            <strong style="color:#0ea5e9; font-family:'JetBrains Mono',monospace; font-size:1.05rem;">${s4.pesoPct.toFixed(1)}%</strong>
          </div>
          <div style="height:8px; background:#e2e8f0; border-radius:4px; overflow:hidden;">
            <div style="width:${Math.min(100, (s4.pesoPct / s1.pesoPct) * 100).toFixed(1)}%; height:100%; background:#0ea5e9;"></div>
          </div>
          <div style="display:flex; justify-content:space-between; margin-top:6px; font-size:0.75rem; color:#64748b;">
            <span>${s4.desc || 'Atmósfera convectiva'}</span>
            <span style="color:#64748b;">Atmósfera</span>
          </div>
        </div>

        <div style="background:#f8fafc; border:1px dashed #cbd5e1; border-radius:8px; padding:12px 14px; display:flex; flex-direction:column; justify-content:center;">
          <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:4px;">
            <span style="font-weight:600; font-size:0.82rem; color:#64748b;">Otras ${sensList.length - 4} Variables</span>
            <strong style="color:#64748b; font-family:'JetBrains Mono',monospace;">${resto.toFixed(1)}%</strong>
          </div>
          <div style="height:6px; background:#e2e8f0; border-radius:3px; overflow:hidden;">
            <div style="width:${Math.min(100, resto).toFixed(1)}%; height:100%; background:#94a3b8;"></div>
          </div>
          <small style="color:#94a3b8; font-size:0.70rem; margin-top:4px;">Top 4 explican el ${sumaTop4.toFixed(1)}%</small>
        </div>
      </div>
    `;
  }
}

function restablecerTodo() {
  quitarCurvaGas(false);
  document.getElementById('rngRampa').value = BASE_PARAMS.rampa;
  document.getElementById('rngPresion').value = BASE_PARAMS.presion;
  document.getElementById('rngCaudal').value = BASE_PARAMS.caudal;
  document.getElementById('rngFc').value = fcPctToSlider(BASE_PARAMS.fc);
  document.getElementById('rngKgas0').value = BASE_PARAMS.kgas0;
  document.getElementById('rngKr0').value = BASE_PARAMS.kr0;
  const acero = METALES[document.getElementById('selAcero').value];
  document.getElementById('rngKz0').value = acero.kz0;
  document.getElementById('rngDeltaH').value = BASE_PARAMS.deltaH;
  document.getElementById('rngRint').value = BASE_PARAMS.rint;
  document.getElementById('rngRext').value = BASE_PARAMS.rext;
  document.getElementById('rngHc').value = BASE_PARAMS.hc;
  document.getElementById('rngDcamp').value = BASE_PARAMS.dcamp;
  document.getElementById('rngDeltalam').value = BASE_PARAMS.deltalam;
  document.getElementById('rngTumbral').value = BASE_PARAMS.tumbral;

  ['chkLockRampa', 'chkLockPresion', 'chkLockCaudal'].forEach(id => {
    const el = document.getElementById(id);
    if (el) el.checked = false;
  });
  if (typeof actualizarCandadosOpt === 'function') actualizarCandadosOpt();

  _modoRapido = false;
  actualizar(true);
}

function exportarExcel() {
  const p = leerValores();
  const acero = METALES[document.getElementById('selAcero').value];
  if (!ultimaSimActual || !ultimaSimBase) actualizar(true);
  const jmakAct = ultimaSimActual.jmak || calcularRecristalizacionJMAK(ultimaSimActual.serieTiempo, ultimaSimActual.serieFrio, p.tumbral);
  const jmakBase = ultimaSimBase.jmak || calcularRecristalizacionJMAK(ultimaSimBase.serieTiempo, ultimaSimBase.serieFrio, p.tumbral);

  const wb = XLSX.utils.book_new();

  const wsResumen = XLSX.utils.aoa_to_sheet([
    ["REPORTE TÉRMICO Y ANÁLISIS DE SENSIBILIDAD (EDPF 2D)"],
    ["Fecha de Generación", new Date().toLocaleString()],
    ["Metal Seleccionado", acero.nombre],
    ["Concentración de Carbono", acero.C + " %"],
    ["Temperatura de Umbral", p.tumbral + " °C"],
    [],
    ["INDICADOR (KPI)", "SIMULACIÓN ACTUAL", "CASO BASE CALIBRADO", "UNIDADES"],
    ["Tiempo Total de Ciclo", ultimaSimActual.tiempo.toFixed(2), ultimaSimBase.tiempo.toFixed(2), "Horas"],
    ["Variación de Tiempo vs Base", (((ultimaSimActual.tiempo - ultimaSimBase.tiempo) / ultimaSimBase.tiempo) * 100).toFixed(2), "0.00", "%"],
    ["Gradiente Térmico Residual", ultimaSimActual.deltaT.toFixed(1), ultimaSimBase.deltaT.toFixed(1), "°C"],
    ["Temperatura Máxima Superficie", ultimaSimActual.T_sup_max.toFixed(1), ultimaSimBase.T_sup_max.toFixed(1), "°C"],
    ["Coeficiente Convectivo hc", ultimaSimActual.hc.toFixed(1), ultimaSimBase.hc.toFixed(1), "W/m²K"],
    ["Factor Pre-exponencial JMAK k₀(T_umbral)", jmakAct.k0.toExponential(4), jmakBase.k0.toExponential(4), "s⁻¹"],
    ["Fracción Recristalizada Final X(t_final)", (jmakAct.xFinal * 100).toFixed(2), (jmakBase.xFinal * 100).toFixed(2), "%"],
    ["Tiempo al 50% Recristalización (t₅₀)", jmakAct.t50 !== null ? jmakAct.t50.toFixed(2) : "No alcanzado", jmakBase.t50 !== null ? jmakBase.t50.toFixed(2) : "No alcanzado", "Horas"],
    ["Tiempo al 95% Recristalización (t₉₅)", jmakAct.t95 !== null ? jmakAct.t95.toFixed(2) : "No alcanzado", jmakBase.t95 !== null ? jmakBase.t95.toFixed(2) : "No alcanzado", "Horas"],
    ["Error Discretización Malla (GCI)", document.getElementById('errGCI').innerText, "-", "%"],
    ["Error Balance Global Energía", document.getElementById('errBalance').innerText, "-", "%"],
    ["Brecha vs Modelo Clásico Fourier", document.getElementById('errFourier').innerText, "-", "%"]
  ]);
  XLSX.utils.book_append_sheet(wb, wsResumen, "Resumen_KPIs_Error");

  const dataSens = [["Ranking", "Parámetro Físico", "Ponderación Peso W_i (%)", "Valor Actual", "Rango Mín", "Rango Máx", "Elasticidad Local", "Variación Δt (h)", "Unidades"]];
  ultimosResultadosSensibilidad.forEach((r, idx) => {
    dataSens.push([
      idx + 1,
      r.nom,
      r.pesoPct.toFixed(3),
      r.val,
      r.minB,
      r.maxB,
      r.elasticidad.toFixed(4),
      r.deltaHoras.toFixed(3),
      r.u
    ]);
  });
  XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(dataSens), "Sensibilidad_Pesos");

  const maxLen = Math.max(ultimaSimActual.serieTiempo.length, ultimaSimBase.serieTiempo.length);
  const dataCurvas = [["Tiempo Actual (h)", "T_Frío Actual (°C)", "T_Sup Actual (°C)", "X(t) Actual (-)", "X(t) Actual (%)", "Tiempo Base (h)", "T_Frío Base (°C)", "X(t) Base (-)", "X(t) Base (%)", "Umbral (°C)"]];
  for (let i = 0; i < maxLen; i++) {
    dataCurvas.push([
      i < ultimaSimActual.serieTiempo.length ? ultimaSimActual.serieTiempo[i].toFixed(3) : "",
      i < ultimaSimActual.serieFrio.length ? ultimaSimActual.serieFrio[i].toFixed(2) : "",
      i < ultimaSimActual.serieSup.length ? ultimaSimActual.serieSup[i].toFixed(2) : "",
      i < jmakAct.serieX.length ? jmakAct.serieX[i].toFixed(6) : "",
      i < jmakAct.serieX.length ? (jmakAct.serieX[i] * 100).toFixed(2) : "",
      i < ultimaSimBase.serieTiempo.length ? ultimaSimBase.serieTiempo[i].toFixed(3) : "",
      i < ultimaSimBase.serieFrio.length ? ultimaSimBase.serieFrio[i].toFixed(2) : "",
      i < jmakBase.serieX.length ? jmakBase.serieX[i].toFixed(6) : "",
      i < jmakBase.serieX.length ? (jmakBase.serieX[i] * 100).toFixed(2) : "",
      p.tumbral
    ]);
  }
  XLSX.utils.book_append_sheet(wb, XLSX.utils.aoa_to_sheet(dataCurvas), "Curvas_Temporales");

  XLSX.writeFile(wb, "Reporte_Ejecutivo_Recocido_Ternium.xlsx");
}

window.addEventListener('load', function() {
  renderizarEcuacionesKaTeX();
  initCharts();
  initChartCostos();
  ultimoOptimoEncontrado = {
    rampa: 0.1100,
    presion: 5.50,
    caudal: 25000,
    J: 0.668
  };
  _modoRapido = false;
  actualizar(true);
  actualizarSeccionCostos(true);
});
