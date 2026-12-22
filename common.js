/* Shared helpers for all figure types. Every module registers itself in MODES. */
const MODES = {};
const FONT = 'Helvetica, Arial, sans-serif';
const INK = '#111';
const PALS = {
  muted: ['#8c8c8c', '#4f7cac', '#d98c4a', '#5aa189', '#b0648e', '#8a79c2', '#c2a14a'],
  grey: ['#bdbdbd', '#7a7a7a', '#4a4a4a', '#9e9e9e', '#5e5e5e', '#2e2e2e'],
  bold: ['#666666', '#1f5fbf', '#e0661b', '#1a9e77', '#c23b7a', '#6b4fc8', '#c9a200']
};
const PAL_CTRL = { id: 'pal', label: 'Colours', type: 'select', options: [['muted', 'Muted'], ['grey', 'Greyscale'], ['bold', 'Bold']] };
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const f3 = v => !isFinite(v) ? '–' : Math.abs(v) >= 1000 ? v.toFixed(0) : Math.abs(v) >= 100 ? v.toFixed(1) : Math.abs(v) >= 1 ? v.toFixed(2) : v === 0 ? '0' : v.toPrecision(3);
const fp = p => p < 1e-4 ? '< 0.0001' : p < 0.001 ? p.toFixed(4) : p.toFixed(3);
const STAR_KEY = ' * p < 0.05, ** p < 0.01, *** p < 0.001, **** p < 0.0001.';
const dfTxt = df => Number.isInteger(df) ? String(df) : df.toFixed(1);

function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || 1, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0)), r = step0 / mag;
  const step = (r < 1.5 ? 1 : r < 3 ? 2 : r < 7 ? 5 : 10) * mag, t = [], a = Math.floor(lo / step + 1e-9), b = Math.ceil(hi / step - 1e-9);
  for (let k = a; k <= b; k++) t.push(+(k * step).toFixed(10));
  return { t, step };
}
const fmtTick = (v, step) => { const d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9)); return v.toFixed(d); };
function wrapWords(s, max, lines = 3) { const w = String(s).split(/\s+/), o = []; let c = ''; for (const x of w) { if (!c) c = x; else if ((c + ' ' + x).length <= max) c += ' ' + x; else { o.push(c); c = x; } } if (c) o.push(c); return o.slice(0, lines); }
const txt = (x, y, s, o = {}) => `<text x="${x}" y="${y}" text-anchor="${o.a || 'middle'}" dominant-baseline="${o.b || 'central'}" font-family="${FONT}" font-size="${o.fs || 16}"${o.w ? ` font-weight="${o.w}"` : ''}${o.it ? ' font-style="italic"' : ''} fill="${o.fill || INK}">${esc(s)}</text>`;
const svgWrap = (W, H, body, label) => `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${W} ${Math.round(H)}" width="${W}" height="${Math.round(H)}" role="img" aria-label="${esc(label || 'Results figure')}"><rect width="${W}" height="${Math.round(H)}" fill="#fff"/>${body}</svg>`;

/* y axis with ticks and rotated label; returns svg string */
function yAxis(Y, ticks, step, mL, mT, PH, label, fs = 16, fmt) {
  let s = `<path d="M${mL},${mT} V${mT + PH}" stroke="${INK}" stroke-width="1.6" fill="none"/>`;
  for (const t of ticks) { const y = Y(t); s += `<path d="M${mL - 7},${y} H${mL}" stroke="${INK}" stroke-width="1.6"/>` + txt(mL - 11, y, fmt ? fmt(t) : fmtTick(t, step), { a: 'end', fs: fs - 1 }); }
  s += `<text transform="translate(22,${mT + PH / 2}) rotate(-90)" text-anchor="middle" dominant-baseline="central" font-family="${FONT}" font-size="${fs}" fill="${INK}">${esc(label || '')}</text>`;
  return s;
}
function xAxis(X, ticks, step, mL, mT, PH, W, mR, label, fs = 16, fmt) {
  let s = `<path d="M${mL},${mT + PH} H${W - mR}" stroke="${INK}" stroke-width="1.6" fill="none"/>`;
  for (const t of ticks) { const x = X(t); s += `<path d="M${x},${mT + PH} V${mT + PH + 7}" stroke="${INK}" stroke-width="1.6"/>` + txt(x, mT + PH + 20, fmt ? fmt(t) : fmtTick(t, step), { fs: fs - 1 }); }
  s += txt(mL + (W - mL - mR) / 2, mT + PH + 50, label || '', { fs });
  return s;
}

/* parse pasted table: returns {head:[], rows:[[cells]]} */
function parseTable(t) {
  const lines = t.replace(/\r/g, '').split('\n').filter(l => l.trim() !== '');
  if (!lines.length) return { head: [], rows: [] };
  const delim = lines.some(l => l.includes('\t')) ? '\t' : lines.some(l => l.includes(';')) && !lines.some(l => l.includes(',')) ? ';' : lines.some(l => l.includes(',')) ? ',' : /\s{2,}|\s+/;
  const unq = c => { c = c.trim(); return c.length > 1 && c[0] === '"' && c[c.length - 1] === '"' ? c.slice(1, -1).replace(/""/g, '"') : c; };
  const csv = l => { const out = []; let cur = '', q = false; for (let i = 0; i < l.length; i++) { const ch = l[i]; if (q) { if (ch === '"' && l[i + 1] === '"') { cur += '"'; i++; } else if (ch === '"') q = false; else cur += ch; } else if (ch === '"') q = true; else if (ch === delim) { out.push(cur); cur = ''; } else cur += ch; } out.push(cur); return out.map(c => c.trim()); };
  const rows = lines.map(l => delim === ',' || delim === ';' ? csv(l) : l.split(delim).map(unq));
  const hasHead = rows[0].some(c => c !== '' && !isNum(c));
  return { head: hasHead ? rows.shift() : [], rows };
}
const isNum = c => c !== '' && c != null && !isNaN(+String(c).replace(/,(?=\d{1,2}$)/, '.'));
const toNum = c => +String(c).replace(/,(?=\d{1,2}$)/, '.');
/* columns of numbers: [{name, vals, raw}] */
function columns(t) {
  const { head, rows } = parseTable(t), k = Math.max(head.length, ...rows.map(r => r.length), 0), out = [];
  for (let j = 0; j < k; j++) { const raw = rows.map(r => isNum(r[j]) ? toNum(r[j]) : null), vals = raw.filter(v => v != null); if (vals.length || head[j]) out.push({ name: (head[j] || 'Column ' + (j + 1)).slice(0, 40), vals, raw }); }
  return out;
}
function table(head, rows) {
  return `<table><thead><tr>${head.map(h => `<th>${esc(h)}</th>`).join('')}</tr></thead><tbody>${rows.map(r => `<tr>${r.map(c => `<td>${esc(c)}</td>`).join('')}</tr>`).join('')}</tbody></table>`;
}
/* simple beeswarm offsets for values already mapped to pixel y */
function swarm(pys, r) {
  const order = pys.map((y, i) => [y, i]).sort((a, b) => a[0] - b[0]), placed = [], off = new Array(pys.length);
  for (const [py, i] of order) { let o = 0, t = 0; const near = placed.filter(q => Math.abs(q.y - py) < r * 2); while (near.some(q => Math.abs(q.x - o) < r * 2.05) && t < 40) { t++; o = (t % 2 ? 1 : -1) * Math.ceil(t / 2) * r * 1.15; } placed.push({ x: o, y: py }); off[i] = o; }
  return off;
}
/* Levenberg–Marquardt least squares for small models. f(x,p) -> y. Returns {p, cov, rss, df, iter} */
function fitLM(f, xs, ys, p0, opts = {}) {
  let p = [...p0], lambda = 1e-3; const n = xs.length, k = p.length, w = opts.w || xs.map(() => 1);
  const rssOf = q => xs.reduce((s, x, i) => { const r = ys[i] - f(x, q); return s + w[i] * r * r; }, 0);
  let rss = rssOf(p), it = 0;
  const jac = q => xs.map(x => q.map((_, j) => { const h = Math.max(1e-7, Math.abs(q[j]) * 1e-6), a = [...q], b = [...q]; a[j] += h; b[j] -= h; return (f(x, a) - f(x, b)) / (2 * h); }));
  const solve = (A, b) => { const m = A.length, M = A.map((r, i) => [...r, b[i]]); for (let c = 0; c < m; c++) { let piv = c; for (let r = c + 1; r < m; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;[M[c], M[piv]] = [M[piv], M[c]]; if (Math.abs(M[c][c]) < 1e-300) return null; for (let r = 0; r < m; r++) if (r !== c) { const fct = M[r][c] / M[c][c]; for (let j = c; j <= m; j++) M[r][j] -= fct * M[c][j]; } } return M.map((r, i) => r[m] / r[i]); };
  const inv = A => { const m = A.length; return A.map((_, j) => solve(A, A.map((__, i) => i === j ? 1 : 0))).reduce((R, col, j) => { if (!col) return null; col.forEach((v, i) => { R[i][j] = v; }); return R; }, A.map(() => new Array(m).fill(0))); };
  for (; it < 300; it++) {
    const J = jac(p), r = xs.map((x, i) => ys[i] - f(x, p));
    const JTJ = Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => J.reduce((s, row, i) => s + w[i] * row[a] * row[b], 0)));
    const JTr = Array.from({ length: k }, (_, a) => J.reduce((s, row, i) => s + w[i] * row[a] * r[i], 0));
    let improved = false;
    for (let tries = 0; tries < 30; tries++) {
      const A = JTJ.map((row, a) => row.map((v, b) => a === b ? v * (1 + lambda) + 1e-12 : v));
      const dp = solve(A, JTr); if (!dp) { lambda *= 10; continue; }
      let q = p.map((v, j) => v + dp[j]); if (opts.clamp) q = opts.clamp(q);
      const r2 = rssOf(q);
      if (isFinite(r2) && r2 < rss) { const rel = (rss - r2) / Math.max(rss, 1e-300); p = q; rss = r2; lambda = Math.max(lambda / 10, 1e-12); improved = true; if (rel < 1e-12) it = 1e9; break; }
      lambda *= 10;
    }
    if (!improved) break;
  }
  const J = jac(p), JTJ = Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => J.reduce((s, row, i) => s + w[i] * row[a] * row[b], 0)));
  const df = n - k, s2 = df > 0 ? rss / df : NaN, iv = inv(JTJ);
  return { p, rss, df, cov: iv ? iv.map(r => r.map(v => v * s2)) : null, ok: isFinite(rss) };
}

/* log10 axis: ticks at decades; labels as plain numbers */
function logTicks(lo, hi) {
  const a = Math.floor(Math.log10(lo) + 1e-9), b = Math.ceil(Math.log10(hi) - 1e-9), t = [];
  for (let k = a; k <= Math.max(b, a + 1); k++) t.push(k);
  return t;
}
const fmtDec = k => { const v = 10 ** k; return k >= 0 ? String(Math.round(v)) : v.toFixed(-k); };
/* split rows with a text label in the first column into ordered groups */
function labelledRows(text) {
  const { head, rows } = parseTable(text), order = [], by = {};
  for (const r of rows) { const g = (r[0] || '').trim(); if (!g) continue; if (!by[g]) { by[g] = []; order.push(g); } by[g].push(r.slice(1).map(c => isNum(c) ? toNum(c) : null)); }
  return { head, order, by };
}

/* seeded random numbers for generated example data */
function rng(seed) { let a = seed >>> 0; const u = () => { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; u.norm = () => { let x = 0; while (!x) x = u(); return Math.sqrt(-2 * Math.log(x)) * Math.cos(2 * Math.PI * u()); }; return u; }
/* inverse standard normal CDF (Acklam) */
function qnorm(p) {
  if (p <= 0) return -Infinity; if (p >= 1) return Infinity;
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239], b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155211572], c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783], d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  const pl = 0.02425; let q, r, x;
  if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
  else if (p <= 1 - pl) { q = p - 0.5; r = q * q; x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1); }
  else { q = Math.sqrt(-2 * Math.log(1 - p)); x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
  // one Halley refinement step
  const e = 0.5 * erfc(-x / Math.SQRT2) - p, u = e * Math.sqrt(2 * Math.PI) * Math.exp(x * x / 2); return x - u / (1 + x * u / 2);
}
function erfc(x) { const z = Math.abs(x), t = 1 / (1 + 0.5 * z), r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277))))))))); return x >= 0 ? r : 2 - r; }
const pnorm = z => 0.5 * erfc(-z / Math.SQRT2);
/* Benjamini–Hochberg adjusted p-values */
function bh(ps) { const n = ps.length, o = ps.map((p, i) => [p, i]).sort((a, b) => b[0] - a[0]), out = new Array(n); let m = 1; o.forEach(([p, i], k) => { m = Math.min(m, p * n / (n - k)); out[i] = m; }); return out; }
/* find a column by header pattern; returns index or -1 */
const findCol = (head, re, skip = []) => head.findIndex((h, i) => !skip.includes(i) && re.test(String(h || '').trim()));
/* symmetric eigen-decomposition (Jacobi); returns {values, vectors (columns)} sorted descending */
function eigSym(A0) {
  const n = A0.length, A = A0.map(r => [...r]), V = A.map((_, i) => A.map((__, j) => i === j ? 1 : 0));
  for (let sweep = 0; sweep < 100; sweep++) {
    let off = 0; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off < 1e-22) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(A[p][q]) < 1e-300) continue;
      const th = (A[q][q] - A[p][p]) / (2 * A[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) { const akp = A[k][p], akq = A[k][q]; A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq; }
      for (let k = 0; k < n; k++) { const apk = A[p][k], aqk = A[q][k]; A[p][k] = c * apk - s * aqk; A[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < n; k++) { const vkp = V[k][p], vkq = V[k][q]; V[k][p] = c * vkp - s * vkq; V[k][q] = s * vkp + c * vkq; }
    }
  }
  const idx = A.map((_, i) => i).sort((a, b) => A[b][b] - A[a][a]);
  return { values: idx.map(i => A[i][i]), vectors: idx.map(i => V.map(r => r[i])) };
}
/* simple non-overlapping text labels: items [{x,y,text}] -> placed [{x,y,tx,ty,text,anchor}] */
function placeLabels(items, bounds, fs = 13) {
  const boxes = [], out = [];
  for (const it of items) {
    const w = it.text.length * fs * .58 + 4, h = fs + 2;
    const cands = [[8, -10, 'start'], [-8, -10, 'end'], [8, 12, 'start'], [-8, 12, 'end'], [14, -22, 'start'], [-14, -22, 'end'], [0, -18, 'middle'], [0, 20, 'middle']];
    for (const [dx, dy, an] of cands) {
      const tx = it.x + dx, ty = it.y + dy, x0 = an === 'start' ? tx : an === 'end' ? tx - w : tx - w / 2, b = [x0, ty - h / 2, x0 + w, ty + h / 2];
      if (b[0] < bounds[0] || b[2] > bounds[2] || b[1] < bounds[1] || b[3] > bounds[3]) continue;
      if (boxes.some(o => !(b[2] < o[0] || b[0] > o[2] || b[3] < o[1] || b[1] > o[3]))) continue;
      boxes.push(b); out.push({ ...it, tx, ty, anchor: an }); break;
    }
  }
  return out;
}
const labelSvg = (pl, fs = 13) => pl.map(l => `<path d="M${l.x.toFixed(1)},${l.y.toFixed(1)} L${(l.tx - (l.anchor === 'start' ? 2 : l.anchor === 'end' ? -2 : 0)).toFixed(1)},${l.ty.toFixed(1)}" stroke="#555" stroke-width=".8"/>` + `<text x="${l.tx.toFixed(1)}" y="${l.ty.toFixed(1)}" text-anchor="${l.anchor}" dominant-baseline="central" font-family="${FONT}" font-size="${fs}" fill="${INK}" stroke="#fff" stroke-width="3" paint-order="stroke"${l.it ? ' font-style="italic"' : ''}>${esc(l.text)}</text>`).join('');
