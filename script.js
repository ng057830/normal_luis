/* ============================================
   UNIFORME Y NORMAL — SESIÓN 8 (LÓGICA JS)
   ============================================ */

// 30 registros exactos de sesion_08_muestra.csv
const SAMPLE_DATA = [
  [1316,5.675,105.788],[1865,7.512,88.669],[2018,2.057,103.864],[2121,5.563,95.247],
  [2780,6.263,106.470],[2893,3.818,91.155],[3523,2.465,88.377],[3546,5.755,101.598],
  [4183,2.992,117.087],[4650,5.264,93.319],[4830,3.164,72.779],[4850,4.657,106.068],
  [5651,3.944,111.185],[5801,6.506,87.200],[5984,4.452,82.866],[6091,7.882,104.094],
  [6526,5.962,102.691],[7247,3.322,110.965],[7401,3.545,97.843],[7405,6.697,114.045],
  [8449,7.859,108.359],[8514,6.768,88.467],[8779,5.181,88.339],[9003,2.894,80.301],
  [9186,5.163,123.584],[9324,4.083,79.232],[9602,7.182,92.519],[9782,4.263,115.895],
  [9891,5.828,99.343],[9940,6.578,83.233]
];

// Densidades de histograma de la población real (N=10.000)
const POP_HIST_D = {
  start: 45, step: 5,
  dens: [0.00002,0.00018,0.00078,0.00096,0.00226,0.0048,0.0085,0.01394,0.01914,0.02322,0.02682,0.02638,0.02406,0.01872,0.0121,0.0086,0.0052,0.00268,0.001,0.00052,0.0001,0.00002]
};
const POP_HIST_T = {
  start: 2, step: 0.5,
  dens: [0.1582,0.169,0.1624,0.1666,0.1678,0.1694,0.1654,0.1648,0.1706,0.1726,0.1604,0.1728]
};

const state = {
  model: 'normal', // 'normal' | 'uniform'
  mu: 100, sigma: 15, opN: 'gt', x1N: 120, x2N: 115,
  a: 2, b: 8, cU: 3.0, dU: 6.5,
  showPop: true,
  simValues: []
};

/* ---------- Funciones matemáticas ---------- */
function erf(x) {
  const s = x < 0 ? -1 : 1;
  x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return s * y;
}
function normCdf(z) { return 0.5 * (1 + erf(z / Math.SQRT2)); }
function normPdf(x, mu, sigma) {
  const z = (x - mu) / sigma;
  return Math.exp(-0.5 * z * z) / (sigma * Math.sqrt(2 * Math.PI));
}
// Aproximación de Acklam para cuantil normal inverso Phi^-1(p)
function normInv(p) {
  if (p <= 0) return -Infinity;
  if (p >= 1) return Infinity;
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.3577518672690, -30.66479806614716, 2.506628277459239];
  const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
  const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
  const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  const plow = 0.02425, phigh = 1 - plow;
  let q, r;
  if (p < plow) {
    q = Math.sqrt(-2 * Math.log(p));
    return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
  }
  if (p <= phigh) {
    q = p - 0.5; r = q * q;
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1);
  }
  q = Math.sqrt(-2 * Math.log(1 - p));
  return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1);
}
function randNormal(mu, sigma) {
  let u = 0, v = 0;
  while (u === 0) u = Math.random();
  while (v === 0) v = Math.random();
  return mu + sigma * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}

/* ---------- KaTeX ---------- */
function initMath() {
  if (typeof renderMathInElement === 'function') {
    renderMathInElement(document.body, {
      delimiters: [
        { left: '\\[', right: '\\]', display: true },
        { left: '\\(', right: '\\)', display: false }
      ],
      throwOnError: false
    });
  }
}

/* ---------- Renderizado principal ---------- */
function updateAll() {
  const isN = state.model === 'normal';
  document.getElementById('params-normal').hidden = !isN;
  document.getElementById('params-uniform').hidden = isN;
  document.getElementById('percentile-box').hidden = !isN;
  document.getElementById('in-x2-n').hidden = state.opN !== 'between';

  // Etiquetas de controles
  document.getElementById('val-mu').textContent = `${state.mu} kg`;
  document.getElementById('val-sigma').textContent = `${state.sigma} kg`;
  document.getElementById('val-a').textContent = `${state.a.toFixed(1)} h`;
  document.getElementById('val-b').textContent = `${state.b.toFixed(1)} h`;

  let probTheo = 0, descTheo = '', meanTheo = 0, varTheo = 0, sdTheo = 0;
  if (isN) {
    meanTheo = state.mu; sdTheo = state.sigma; varTheo = sdTheo * sdTheo;
    const z1 = (state.x1N - state.mu) / state.sigma;
    const z2 = (state.x2N - state.mu) / state.sigma;
    if (state.opN === 'gt') {
      probTheo = 1 - normCdf(z1);
      descTheo = `z = (${state.x1N} − ${state.mu}) / ${state.sigma} = ${z1.toFixed(3)} → 1 − Φ(z)`;
      document.getElementById('val-event-n').textContent = `D > ${state.x1N}`;
    } else if (state.opN === 'lt') {
      probTheo = normCdf(z1);
      descTheo = `z = (${state.x1N} − ${state.mu}) / ${state.sigma} = ${z1.toFixed(3)} → Φ(z)`;
      document.getElementById('val-event-n').textContent = `D ≤ ${state.x1N}`;
    } else {
      const lo = Math.min(state.x1N, state.x2N), hi = Math.max(state.x1N, state.x2N);
      const zlo = (lo - state.mu) / state.sigma, zhi = (hi - state.mu) / state.sigma;
      probTheo = normCdf(zhi) - normCdf(zlo);
      descTheo = `Φ(${zhi.toFixed(2)}) − Φ(${zlo.toFixed(2)})`;
      document.getElementById('val-event-n').textContent = `${lo} ≤ D ≤ ${hi}`;
    }
    document.getElementById('chart-title').textContent = `Densidad Normal N(${state.mu}, ${state.sigma}) y Área de Probabilidad`;
    document.getElementById('ref-prob').textContent = '9.06 %';
    document.getElementById('ref-desc').textContent = 'P(D>120) en N=10.000 (Muestra n=30: 3.33 %)';
    document.getElementById('ref-pop-stats').textContent = '99.90 / 14.78 kg';
    document.getElementById('ref-samp-stats').textContent = '98.02 / 12.71 kg';
  } else {
    const lo = Math.min(state.cU, state.dU), hi = Math.max(state.cU, state.dU);
    const clipLo = Math.max(state.a, Math.min(state.b, lo));
    const clipHi = Math.max(state.a, Math.min(state.b, hi));
    probTheo = Math.max(0, (clipHi - clipLo) / (state.b - state.a));
    meanTheo = (state.a + state.b) / 2;
    varTheo = ((state.b - state.a) ** 2) / 12;
    sdTheo = Math.sqrt(varTheo);
    descTheo = `(${clipHi.toFixed(1)} − ${clipLo.toFixed(1)}) / (${state.b.toFixed(1)} − ${state.a.toFixed(1)})`;
    document.getElementById('val-event-u').textContent = `${lo.toFixed(1)} ≤ T ≤ ${hi.toFixed(1)}`;
    document.getElementById('chart-title').textContent = `Densidad Uniforme U(${state.a.toFixed(1)}, ${state.b.toFixed(1)}) y Área`;
    document.getElementById('ref-prob').textContent = '58.35 %';
    document.getElementById('ref-desc').textContent = 'P(3≤T≤6.5) en N=10.000 (Muestra n=30: 60.00 %)';
    document.getElementById('ref-pop-stats').textContent = '5.02 / 1.73 h';
    document.getElementById('ref-samp-stats').textContent = '5.11 / 1.65 h';
  }

  document.getElementById('theo-prob').textContent = `${(probTheo * 100).toFixed(2)} %`;
  document.getElementById('theo-desc').textContent = descTheo;
  document.getElementById('theo-mean').textContent = meanTheo.toFixed(2);
  document.getElementById('theo-sd').textContent = `${varTheo.toFixed(2)} / ${sdTheo.toFixed(2)}`;

  updateSimCards();
  updatePercentile();
  renderDensitySVG();
}

function meetsEvent(v) {
  if (state.model === 'normal') {
    if (state.opN === 'gt') return v > state.x1N;
    if (state.opN === 'lt') return v <= state.x1N;
    const lo = Math.min(state.x1N, state.x2N), hi = Math.max(state.x1N, state.x2N);
    return v >= lo && v <= hi;
  } else {
    const lo = Math.min(state.cU, state.dU), hi = Math.max(state.cU, state.dU);
    return v >= lo && v <= hi;
  }
}

function updateSimCards() {
  const vals = state.simValues;
  if (!vals.length) {
    document.getElementById('sim-prob').textContent = '—';
    document.getElementById('sim-desc').textContent = 'Pulsa «Extraer Muestra Aleatoria» para simular';
    document.getElementById('sim-mean').textContent = '—';
    document.getElementById('sim-sd').textContent = '—';
    return;
  }
  const n = vals.length;
  const mean = vals.reduce((a, b) => a + b, 0) / n;
  const sd = Math.sqrt(vals.reduce((acc, v) => acc + (v - mean) ** 2, 0) / (n - 1));
  const hits = vals.filter(meetsEvent).length;
  document.getElementById('sim-prob').textContent = `${((hits / n) * 100).toFixed(2)} %`;
  document.getElementById('sim-desc').textContent = `${hits} de ${n} observaciones cumplen la condición`;
  document.getElementById('sim-mean').textContent = mean.toFixed(2);
  document.getElementById('sim-sd').textContent = sd.toFixed(2);
}

function updatePercentile() {
  const pPct = parseInt(document.getElementById('in-perc').value, 10);
  document.getElementById('val-perc').textContent = `${pPct} %`;
  const p = pPct / 100;
  const z = normInv(p);
  const xp = state.mu + z * state.sigma;
  document.getElementById('percentile-result').innerHTML =
    `Para cubrir el <strong>${pPct} %</strong> de los días: <strong>z<sub>${p.toFixed(2)}</sub> = ${z.toFixed(4)}</strong> &rarr; ` +
    `<strong>x<sub>${p.toFixed(2)}</sub> = ${state.mu} + (${z.toFixed(4)})(${state.sigma}) = ${xp.toFixed(2)} kg</strong>.`;
}

function renderDensitySVG() {
  const W = 820, H = 260, padL = 48, padR = 24, padT = 18, padB = 34;
  const plotW = W - padL - padR, plotH = H - padT - padB;
  const isN = state.model === 'normal';

  const xMin = isN ? state.mu - 3.6 * state.sigma : Math.min(state.a - 1.2, 0);
  const xMax = isN ? state.mu + 3.6 * state.sigma : Math.max(state.b + 1.2, 10);
  const yMax = isN ? normPdf(state.mu, state.mu, state.sigma) * 1.25 : (1 / (state.b - state.a)) * 1.45;

  const sx = x => padL + ((x - xMin) / (xMax - xMin)) * plotW;
  const sy = y => padT + plotH - (y / yMax) * plotH;

  let parts = [];
  parts.push(`<svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Gráfico de densidad">`);

  // Población real (histograma gris si está activo y parámetros cercanos a Ficha 8)
  if (state.showPop) {
    const h = isN ? POP_HIST_D : POP_HIST_T;
    h.dens.forEach((d, i) => {
      const bx0 = h.start + i * h.step, bx1 = bx0 + h.step;
      if (bx1 < xMin || bx0 > xMax) return;
      const x0 = sx(Math.max(xMin, bx0)), x1 = sx(Math.min(xMax, bx1));
      const y0 = sy(d), bh = sy(0) - y0;
      parts.push(`<rect x="${x0.toFixed(1)}" y="${y0.toFixed(1)}" width="${Math.max(0, x1 - x0 - 1).toFixed(1)}" height="${Math.max(0, bh).toFixed(1)}" fill="#94A3B8" opacity="0.35"/>`);
    });
  }

  // Histograma de muestra simulada (contorno verde)
  if (state.simValues.length >= 10) {
    const bins = isN ? 14 : 10;
    const bw = (xMax - xMin) / bins;
    const counts = new Array(bins).fill(0);
    state.simValues.forEach(v => {
      const idx = Math.floor((v - xMin) / bw);
      if (idx >= 0 && idx < bins) counts[idx]++;
    });
    const n = state.simValues.length;
    counts.forEach((cnt, i) => {
      const dens = cnt / (n * bw);
      const x0 = sx(xMin + i * bw), x1 = sx(xMin + (i + 1) * bw);
      const y0 = sy(Math.min(yMax, dens)), bh = sy(0) - y0;
      parts.push(`<rect x="${x0.toFixed(1)}" y="${y0.toFixed(1)}" width="${Math.max(0, x1 - x0 - 1).toFixed(1)}" height="${Math.max(0, bh).toFixed(1)}" fill="rgba(59,109,17,0.14)" stroke="#3B6D11" stroke-width="1.3"/>`);
    });
  }

  // Curva teórica + área sombreada
  const steps = 180;
  let curvePts = [];
  let shadePts = [];
  let shLo = xMin, shHi = xMax;
  if (isN) {
    if (state.opN === 'gt') { shLo = state.x1N; shHi = xMax; }
    else if (state.opN === 'lt') { shLo = xMin; shHi = state.x1N; }
    else { shLo = Math.min(state.x1N, state.x2N); shHi = Math.max(state.x1N, state.x2N); }
  } else {
    shLo = Math.max(state.a, Math.min(state.cU, state.dU));
    shHi = Math.min(state.b, Math.max(state.cU, state.dU));
  }

  if (isN) {
    for (let i = 0; i <= steps; i++) {
      const x = xMin + (i / steps) * (xMax - xMin);
      const y = normPdf(x, state.mu, state.sigma);
      curvePts.push(`${sx(x).toFixed(1)},${sy(y).toFixed(1)}`);
      if (x >= shLo && x <= shHi) shadePts.push(`${sx(x).toFixed(1)},${sy(y).toFixed(1)}`);
    }
    if (shadePts.length > 1) {
      const poly = `${sx(Math.max(xMin, shLo)).toFixed(1)},${sy(0).toFixed(1)} ` + shadePts.join(' ') + ` ${sx(Math.min(xMax, shHi)).toFixed(1)},${sy(0).toFixed(1)}`;
      parts.push(`<polygon points="${poly}" fill="rgba(24,95,165,0.28)"/>`);
    }
    parts.push(`<polyline points="${curvePts.join(' ')}" fill="none" stroke="#185FA5" stroke-width="2.5"/>`);
  } else {
    const h = 1 / (state.b - state.a);
    if (shHi > shLo) {
      parts.push(`<rect x="${sx(shLo).toFixed(1)}" y="${sy(h).toFixed(1)}" width="${(sx(shHi) - sx(shLo)).toFixed(1)}" height="${(sy(0) - sy(h)).toFixed(1)}" fill="rgba(24,95,165,0.28)"/>`);
    }
    parts.push(`<polyline points="${sx(xMin).toFixed(1)},${sy(0).toFixed(1)} ${sx(state.a).toFixed(1)},${sy(0).toFixed(1)} ${sx(state.a).toFixed(1)},${sy(h).toFixed(1)} ${sx(state.b).toFixed(1)},${sy(h).toFixed(1)} ${sx(state.b).toFixed(1)},${sy(0).toFixed(1)} ${sx(xMax).toFixed(1)},${sy(0).toFixed(1)}" fill="none" stroke="#185FA5" stroke-width="2.5"/>`);
  }

  // Eje X y marcas
  parts.push(`<line x1="${padL}" y1="${sy(0)}" x2="${W - padR}" y2="${sy(0)}" stroke="#1C1B18" stroke-width="1.2"/>`);
  const ticks = 6;
  for (let i = 0; i <= ticks; i++) {
    const xv = xMin + (i / ticks) * (xMax - xMin);
    const px = sx(xv);
    parts.push(`<line x1="${px.toFixed(1)}" y1="${sy(0)}" x2="${px.toFixed(1)}" y2="${(sy(0) + 5).toFixed(1)}" stroke="#6B6A66"/>`);
    parts.push(`<text x="${px.toFixed(1)}" y="${H - 10}" text-anchor="middle" font-size="11.5" fill="#6B6A66">${isN ? xv.toFixed(0) : xv.toFixed(1)}</text>`);
  }
  parts.push(`</svg>`);
  document.getElementById('density-svg-wrap').innerHTML = parts.join('');
}

/* ---------- Explorador de tipificación (Teoría) ---------- */
function updateZExplorer() {
  const x = parseFloat(document.getElementById('explorer-x').value);
  const z = (x - 100) / 15;
  const pLe = normCdf(z), pGt = 1 - pLe;
  document.getElementById('explorer-x-val').textContent = `x = ${x} kg`;
  document.getElementById('explorer-x-result').innerHTML =
    `<strong>z = (${x} − 100) / 15 = ${z.toFixed(3)}</strong> &nbsp;|&nbsp; ` +
    `P(D &le; ${x}) = <strong>${(pLe * 100).toFixed(2)} %</strong> &nbsp;|&nbsp; ` +
    `P(D &gt; ${x}) = <strong>${(pGt * 100).toFixed(2)} %</strong>`;
}

/* ---------- Tabla muestra 30 filas + Descarga CSV ---------- */
function populateSampleTable() {
  const tbody = document.getElementById('sample-tbody');
  tbody.innerHTML = SAMPLE_DATA.map((r, i) => {
    const gt = r[2] > 120;
    return `<tr class="${gt ? 'row-highlight' : ''}"><td>${i + 1}</td><td>${r[0]}</td><td>${r[1].toFixed(3)}</td><td>${r[2].toFixed(3)}</td><td>${gt ? '<strong>Sí</strong>' : 'No'}</td></tr>`;
  }).join('');
}

function downloadSampleCSV() {
  const header = 'id_pob,entrega_h,demanda_kg\n';
  const body = SAMPLE_DATA.map(r => `${r[0]},${r[1]},${r[2]}`).join('\n') + '\n';
  const blob = new Blob([header + body], { type: 'text/csv;charset=utf-8;' });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'sesion_08_muestra.csv';
  a.click();
}

/* ---------- Quiz tipo examen ---------- */
const QUIZ = [
  {
    q: '1. Señale la afirmación correcta sobre la distribución Normal N(μ, σ):',
    opts: ['Es discreta.', 'Puede ser asimétrica.', 'Es continua y simétrica respecto a su media μ.', 'Su varianza siempre vale 1.'],
    ans: 2,
    fb: 'La Normal es continua, acampanada y perfectamente simétrica alrededor de μ.'
  },
  {
    q: '2. Si T ~ U(2, 8), ¿cuánto vale Var(T)?',
    opts: ['3', '5', '6', '36'],
    ans: 0,
    fb: 'Var(T) = (b − a)² / 12 = (8 − 2)² / 12 = 36 / 12 = 3.'
  },
  {
    q: '3. En una variable continua D ~ N(100, 15), ¿cuánto vale P(D = 100)?',
    opts: ['0.50', '0.0266', '0', '1'],
    ans: 2,
    fb: 'En cualquier distribución continua la probabilidad de un punto aislado es siempre exactamente 0.'
  },
  {
    q: '4. Para D ~ N(100, 15), ¿qué valor tipificado z corresponde a x = 130?',
    opts: ['z = 1.5', 'z = 2.0', 'z = 30', 'z = 0.5'],
    ans: 1,
    fb: 'z = (130 − 100) / 15 = 30 / 15 = 2.0.'
  },
  {
    q: '5. Si z₀.₉₀ = 1.2816 en N(0,1), el percentil 90 de D ~ N(100, 15) es:',
    opts: ['101.28 kg', '112.82 kg', '119.22 kg', '128.16 kg'],
    ans: 2,
    fb: 'Destipificando: d₀.₉₀ = μ + z·σ = 100 + 1.2816 × 15 = 119.22 kg.'
  }
];
let quizScore = 0;

function renderQuiz() {
  quizScore = 0;
  document.getElementById('quiz-score').textContent = `Puntuación: 0 / ${QUIZ.length}`;
  const container = document.getElementById('quiz-list');
  container.innerHTML = QUIZ.map((item, qi) => `
    <div class="quiz-item" data-qi="${qi}">
      <div class="quiz-q">${item.q}</div>
      <div class="quiz-opts">
        ${item.opts.map((opt, oi) => `<button class="quiz-opt" data-oi="${oi}">${opt}</button>`).join('')}
      </div>
      <div class="quiz-fb" hidden></div>
    </div>
  `).join('');

  container.querySelectorAll('.quiz-item').forEach(el => {
    const qi = parseInt(el.dataset.qi, 10);
    const btns = el.querySelectorAll('.quiz-opt');
    const fb = el.querySelector('.quiz-fb');
    btns.forEach(btn => {
      btn.addEventListener('click', () => {
        const oi = parseInt(btn.dataset.oi, 10);
        btns.forEach(b => b.disabled = true);
        if (oi === QUIZ[qi].ans) {
          btn.classList.add('correct');
          quizScore++;
          document.getElementById('quiz-score').textContent = `Puntuación: ${quizScore} / ${QUIZ.length}`;
        } else {
          btn.classList.add('wrong');
          btns[QUIZ[qi].ans].classList.add('correct');
        }
        fb.textContent = QUIZ[qi].fb;
        fb.hidden = false;
      });
    });
  });
}

/* ---------- Eventos ---------- */
document.addEventListener('DOMContentLoaded', () => {
  // Pestañas
  document.querySelectorAll('.toggle-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.toggle-btn').forEach(b => { b.classList.remove('active'); b.setAttribute('aria-selected', 'false'); });
      document.querySelectorAll('.view').forEach(v => v.classList.remove('active'));
      btn.classList.add('active'); btn.setAttribute('aria-selected', 'true');
      document.getElementById('view-' + btn.dataset.tab).classList.add('active');
    });
  });

  // Selector Normal / Uniforme
  document.querySelectorAll('.scenario-btn').forEach(btn => {
    btn.addEventListener('click', () => {
      document.querySelectorAll('.scenario-btn').forEach(b => b.classList.remove('active'));
      btn.classList.add('active');
      state.model = btn.dataset.model;
      state.simValues = [];
      updateAll();
    });
  });

  // Sliders e inputs
  document.getElementById('in-mu').addEventListener('input', e => { state.mu = +e.target.value; state.simValues = []; updateAll(); });
  document.getElementById('in-sigma').addEventListener('input', e => { state.sigma = +e.target.value; state.simValues = []; updateAll(); });
  document.getElementById('in-op-n').addEventListener('change', e => { state.opN = e.target.value; updateAll(); });
  document.getElementById('in-x1-n').addEventListener('input', e => { state.x1N = +e.target.value; updateAll(); });
  document.getElementById('in-x2-n').addEventListener('input', e => { state.x2N = +e.target.value; updateAll(); });

  document.getElementById('in-a').addEventListener('input', e => {
    state.a = +e.target.value;
    if (state.b <= state.a + 0.5) { state.b = state.a + 1; document.getElementById('in-b').value = state.b; }
    state.simValues = []; updateAll();
  });
  document.getElementById('in-b').addEventListener('input', e => {
    state.b = +e.target.value;
    if (state.a >= state.b - 0.5) { state.a = state.b - 1; document.getElementById('in-a').value = state.a; }
    state.simValues = []; updateAll();
  });
  document.getElementById('in-x1-u').addEventListener('input', e => { state.cU = +e.target.value; updateAll(); });
  document.getElementById('in-x2-u').addEventListener('input', e => { state.dU = +e.target.value; updateAll(); });

  document.getElementById('toggle-pop-overlay').addEventListener('change', e => { state.showPop = e.target.checked; renderDensitySVG(); });
  document.getElementById('in-perc').addEventListener('input', updatePercentile);
  document.getElementById('explorer-x').addEventListener('input', updateZExplorer);

  // Botón Simular
  document.getElementById('btn-sim-run').addEventListener('click', () => {
    const n = parseInt(document.getElementById('sim-n').value, 10);
    state.simValues = [];
    for (let i = 0; i < n; i++) {
      state.simValues.push(state.model === 'normal' ? randNormal(state.mu, state.sigma) : state.a + Math.random() * (state.b - state.a));
    }
    updateSimCards();
    renderDensitySVG();
  });

  document.getElementById('btn-sim-reset').addEventListener('click', () => { state.simValues = []; updateSimCards(); renderDensitySVG(); });

  document.getElementById('btn-sim-default').addEventListener('click', () => {
    state.mu = 100; state.sigma = 15; state.opN = 'gt'; state.x1N = 120; state.x2N = 115;
    state.a = 2; state.b = 8; state.cU = 3.0; state.dU = 6.5; state.simValues = [];
    document.getElementById('in-mu').value = 100; document.getElementById('in-sigma').value = 15;
    document.getElementById('in-op-n').value = 'gt'; document.getElementById('in-x1-n').value = 120;
    document.getElementById('in-a').value = 2; document.getElementById('in-b').value = 8;
    document.getElementById('in-x1-u').value = 3.0; document.getElementById('in-x2-u').value = 6.5;
    document.getElementById('in-perc').value = 90;
    updateAll();
  });

  // Botones desde Ejercicio Examen
  document.getElementById('btn-load-normal').addEventListener('click', () => {
    document.querySelector('[data-model="normal"]').click();
    document.querySelector('[data-tab="sim"]').click();
  });
  document.getElementById('btn-load-uniform').addEventListener('click', () => {
    document.querySelector('[data-model="uniform"]').click();
    document.querySelector('[data-tab="sim"]').click();
  });

  document.getElementById('btn-download-csv').addEventListener('click', downloadSampleCSV);
  document.getElementById('btn-quiz-reset').addEventListener('click', renderQuiz);

  populateSampleTable();
  updateZExplorer();
  renderQuiz();
  updateAll();
});
