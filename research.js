/* Research plots: response surface, UMAP, genomic island map, circular phylogeny. */

const VIRIDIS = ['#440154', '#482878', '#3e4989', '#31688e', '#26828e', '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725'];
const CAT = ['#4f7cac', '#d98c4a', '#5aa189', '#b0648e', '#8a79c2', '#c2a14a', '#d0605e', '#6aa6c8', '#9bbf5a', '#7c5a3c', '#e39bc0', '#8c8c8c'];
function rampColor(t, stops = VIRIDIS) {
  t = Math.max(0, Math.min(1, t)); const f = t * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(f)), u = f - i;
  const a = stops[i], b = stops[i + 1], h = (s, k) => parseInt(s.slice(1 + 2 * k, 3 + 2 * k), 16);
  return '#' + [0, 1, 2].map(k => Math.round(h(a, k) + (h(b, k) - h(a, k)) * u).toString(16).padStart(2, '0')).join('');
}
function matInv(A) {
  const n = A.length, M = A.map((r, i) => [...r, ...A.map((_, j) => i === j ? 1 : 0)]);
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    [M[c], M[p]] = [M[p], M[c]]; const v = M[c][c]; if (Math.abs(v) < 1e-12) return null;
    for (let j = 0; j < 2 * n; j++) M[c][j] /= v;
    for (let r = 0; r < n; r++) if (r !== c) { const f = M[r][c]; for (let j = 0; j < 2 * n; j++) M[r][j] -= f * M[c][j]; }
  }
  return M.map(r => r.slice(n));
}
/* ordinary least squares with standard errors */
function ols(X, y) {
  const n = X.length, k = X[0].length, XtX = Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => X.reduce((s, r) => s + r[a] * r[b], 0)));
  const iv = matInv(XtX); if (!iv) return null;
  const Xty = Array.from({ length: k }, (_, a) => X.reduce((s, r, i) => s + r[a] * y[i], 0)), b = iv.map(r => r.reduce((s, v, j) => s + v * Xty[j], 0));
  const fit = X.map(r => r.reduce((s, v, j) => s + v * b[j], 0)), rss = y.reduce((s, v, i) => s + (v - fit[i]) ** 2, 0), ym = S.mean(y), tss = y.reduce((s, v) => s + (v - ym) ** 2, 0);
  const df = n - k, s2 = rss / df, se = iv.map((r, j) => Math.sqrt(r[j] * s2)), t = b.map((v, j) => v / se[j]);
  const F = ((tss - rss) / (k - 1)) / s2;
  return { b, se, t, p: t.map(v => S.tTwoSided(Math.abs(v), df)), df, r2: 1 - rss / tss, adj: 1 - (rss / df) / (tss / (n - 1)), F, pF: S.fUpper(F, k - 1, df), k, n, s: Math.sqrt(s2) };
}
function colorBar(x, y, h, lo, hi, label, fs) {
  let s = `<defs><linearGradient id="cb" x1="0" y1="1" x2="0" y2="0">${VIRIDIS.map((c, i) => `<stop offset="${i / (VIRIDIS.length - 1)}" stop-color="${c}"/>`).join('')}</linearGradient></defs><rect x="${x}" y="${y}" width="14" height="${h}" fill="url(#cb)"/>`;
  const tk = niceTicks(lo, hi).t.filter(v => v >= lo - 1e-9 && v <= hi + 1e-9), st = niceTicks(lo, hi).step;
  tk.forEach(v => { const yy = y + h - (v - lo) / (hi - lo) * h; s += `<path d="M${x + 14},${yy} H${x + 19}" stroke="${INK}"/>` + txt(x + 23, yy, fmtTick(v, st), { a: 'start', fs: fs - 3 }); });
  return s + `<text transform="translate(${x + 72},${y + h / 2}) rotate(-90)" text-anchor="middle" dominant-baseline="central" font-family="${FONT}" font-size="${fs - 2}" fill="${INK}">${esc(label)}</text>`;
}

/* ---------- response surface ---------- */
function contourSegs(Z, xs, ys, lev) {
  const segs = [], ny = Z.length, nx = Z[0].length, ip = (a, b, va, vb) => a + (b - a) * (lev - va) / (vb - va);
  for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
    const v = [Z[j][i], Z[j][i + 1], Z[j + 1][i + 1], Z[j + 1][i]], c = v.map(q => q >= lev ? 1 : 0), idx = c[0] | c[1] << 1 | c[2] << 2 | c[3] << 3;
    if (idx === 0 || idx === 15) continue;
    const x0 = xs[i], x1 = xs[i + 1], y0 = ys[j], y1 = ys[j + 1];
    const e = [[ip(x0, x1, v[0], v[1]), y0], [x1, ip(y0, y1, v[1], v[2])], [ip(x0, x1, v[3], v[2]), y1], [x0, ip(y0, y1, v[0], v[3])]];
    const T = { 1: [[3, 0]], 2: [[0, 1]], 3: [[3, 1]], 4: [[1, 2]], 5: [[3, 0], [1, 2]], 6: [[0, 2]], 7: [[3, 2]], 8: [[2, 3]], 9: [[0, 2]], 10: [[0, 1], [2, 3]], 11: [[1, 2]], 12: [[1, 3]], 13: [[0, 1]], 14: [[0, 3]] }[idx];
    T.forEach(([a, b]) => segs.push([e[a], e[b]]));
  }
  return segs;
}
MODES.rsm = {
  name: 'Response surface', group: 'Research plots',
  hint: 'Three columns: factor 1, factor 2 and the response, one row per run (for example a central composite design). Names in the first row become the labels.',
  examples: [{ label: 'Yield by temperature and pH', set: { model: 'quad', view: 'contour' }, data: EXAMPLES.rsm }],
  controls: [
    { id: 'view', label: 'View', type: 'select', options: [['contour', 'Contour map'], ['3d', '3D surface']] },
    { id: 'model', label: 'Model', type: 'select', options: [['quad', 'Full quadratic'], ['inter', 'Linear + interaction']] },
    { id: 'pts', label: 'Show the measured runs', type: 'check', full: true }
  ],
  defaults: { pts: true },
  render(text, o) {
    const cols = columns(text).filter(c => c.vals.length);
    if (cols.length < 3) return { warn: 'Paste three columns: factor 1, factor 2 and the response.' };
    const R = []; cols[0].raw.forEach((v, i) => { const a = cols[1].raw[i], y = cols[2].raw[i]; if (v != null && a != null && y != null) R.push([v, a, y]); });
    const quad = o.model !== 'inter', need = quad ? 7 : 5;
    if (R.length < need) return { warn: `This model needs at least ${need} runs.` };
    const lo1 = Math.min(...R.map(r => r[0])), hi1 = Math.max(...R.map(r => r[0])), lo2 = Math.min(...R.map(r => r[1])), hi2 = Math.max(...R.map(r => r[1]));
    if (hi1 === lo1 || hi2 === lo2) return { warn: 'Each factor needs at least two different levels.' };
    const c1 = v => (v - (lo1 + hi1) / 2) / ((hi1 - lo1) / 2), c2 = v => (v - (lo2 + hi2) / 2) / ((hi2 - lo2) / 2);
    const row = (a, b) => quad ? [1, a, b, a * a, b * b, a * b] : [1, a, b, a * b];
    const fit = ols(R.map(r => row(c1(r[0]), c2(r[1]))), R.map(r => r[2]));
    if (!fit) return { warn: 'The runs don’t spread enough to fit this model. Try the simpler model or add runs.' };
    const pred = (a, b) => row(c1(a), c2(b)).reduce((s, v, j) => s + v * fit.b[j], 0);
    const N = o.view === '3d' ? 30 : 80, gx = Array.from({ length: N }, (_, i) => lo1 + (hi1 - lo1) * i / (N - 1)), gy = Array.from({ length: N }, (_, j) => lo2 + (hi2 - lo2) * j / (N - 1));
    const Z = gy.map(b => gx.map(a => pred(a, b))), zAll = Z.flat(), zlo = Math.min(...zAll, ...R.map(r => r[2])), zhi = Math.max(...zAll, ...R.map(r => r[2]));
    const n1 = cols[0].name, n2 = cols[1].name, ny = cols[2].name, fs = 17;
    // stationary point (coded units)
    let stat = null;
    if (quad) {
      const [, b1, b2, b11, b22, b12] = fit.b, det = 4 * b11 * b22 - b12 * b12;
      if (Math.abs(det) > 1e-12) {
        const a = (-b1 * 2 * b22 + b2 * b12) / det, b = (-2 * b11 * b2 + b12 * b1) / det;
        const tr = b11 + b22, dd = b11 * b22 - b12 * b12 / 4, kind = dd > 0 ? (tr < 0 ? 'maximum' : 'minimum') : 'saddle point';
        const x1 = (lo1 + hi1) / 2 + a * (hi1 - lo1) / 2, x2 = (lo2 + hi2) / 2 + b * (hi2 - lo2) / 2;
        stat = { x1, x2, y: pred(x1, x2), kind, inside: Math.abs(a) <= 1 + 1e-9 && Math.abs(b) <= 1 + 1e-9 };
      }
    }
    let s = '', W, H;
    if (o.view === '3d') {
      W = 720; H = 560;
      const cos = Math.cos(Math.PI / 6), sin = Math.sin(Math.PI / 6), Pr = (u, v, z) => [(u - v) * cos, (u + v) * sin - (z - zlo) / (zhi - zlo) * 1.1];
      const cs = []; [-1, 1].forEach(u => [-1, 1].forEach(v => [zlo, zhi].forEach(z => cs.push(Pr(u, v, z)))));
      const bx0 = Math.min(...cs.map(p => p[0])), bx1 = Math.max(...cs.map(p => p[0])), by0 = Math.min(...cs.map(p => p[1])), by1 = Math.max(...cs.map(p => p[1]));
      const rx = 100, rw = W - 170 - rx, ry = 30, rh = H - 100 - ry, kk = Math.min(rw / (bx1 - bx0), rh / (by1 - by0));
      const P = (u, v, z) => { const p = Pr(u, v, z); return [rx + (rw - (bx1 - bx0) * kk) / 2 + (p[0] - bx0) * kk, ry + (p[1] - by0) * kk]; };
      const U = i => -1 + 2 * i / (N - 1);
      const back = [P(-1, -1, zlo), P(1, -1, zlo), P(1, 1, zlo), P(-1, 1, zlo)];
      s += `<path d="M${back.map(p => p.map(v => v.toFixed(1)).join(',')).join('L')}Z" fill="#f4f4f4" stroke="#bbb"/>`;
      [[-1, -1], [1, -1], [-1, 1]].forEach(([u, v]) => { const a = P(u, v, zlo), b = P(u, v, zhi); s += `<path d="M${a[0]},${a[1]} L${b[0]},${b[1]}" stroke="#ccc" stroke-dasharray="3 3"/>`; });
      const quads = [];
      for (let j = 0; j < N - 1; j++) for (let i = 0; i < N - 1; i++) { const z = (Z[j][i] + Z[j][i + 1] + Z[j + 1][i] + Z[j + 1][i + 1]) / 4; quads.push({ d: U(i) + U(j), pts: [P(U(i), U(j), Z[j][i]), P(U(i + 1), U(j), Z[j][i + 1]), P(U(i + 1), U(j + 1), Z[j + 1][i + 1]), P(U(i), U(j + 1), Z[j + 1][i])], c: rampColor((z - zlo) / (zhi - zlo)) }); }
      quads.sort((a, b) => a.d - b.d).forEach(q => { s += `<path d="M${q.pts.map(p => p[0].toFixed(1) + ',' + p[1].toFixed(1)).join('L')}Z" fill="${q.c}" stroke="#fff" stroke-opacity=".35" stroke-width=".6"/>`; });
      if (o.pts) R.forEach(r => { const p = P(c1(r[0]), c2(r[1]), r[2]); s += `<circle cx="${p[0].toFixed(1)}" cy="${p[1].toFixed(1)}" r="4.5" fill="#111" stroke="#fff" stroke-width="1.2"/>`; });
      // axes along the front edges
      const e1a = P(-1, 1, zlo), e1b = P(1, 1, zlo), e2a = P(1, -1, zlo), e2b = P(1, 1, zlo);
      s += `<path d="M${e1a[0]},${e1a[1]} L${e1b[0]},${e1b[1]} M${e2a[0]},${e2a[1]} L${e2b[0]},${e2b[1]}" stroke="${INK}" stroke-width="1.4"/>`;
      s += txt(e1a[0] - 6, e1a[1] + 16, f3(lo1), { fs: fs - 3 }) + txt(e1b[0] - 14, e1b[1] + 16, f3(hi1), { fs: fs - 3 }) + txt((e1a[0] + e1b[0]) / 2 - 22, (e1a[1] + e1b[1]) / 2 + 30, n1, { fs: fs - 1 });
      s += txt(e2a[0] + 8, e2a[1] + 16, f3(lo2), { fs: fs - 3 }) + txt((e2a[0] + e2b[0]) / 2 + 26, (e2a[1] + e2b[1]) / 2 + 30, n2, { fs: fs - 1 });
      const za = P(-1, 1, zlo), zb = P(-1, 1, zhi), zt = niceTicks(zlo, zhi);
      s += `<path d="M${za[0]},${za[1]} L${zb[0]},${zb[1]}" stroke="${INK}" stroke-width="1.4"/>`;
      zt.t.filter(v => v >= zlo && v <= zhi).forEach(v => { const p = P(-1, 1, v); s += `<path d="M${p[0] - 6},${p[1]} H${p[0]}" stroke="${INK}"/>` + txt(p[0] - 10, p[1], fmtTick(v, zt.step), { a: 'end', fs: fs - 3 }); });
      s += `<text transform="translate(${za[0] - 58},${(za[1] + zb[1]) / 2}) rotate(-90)" text-anchor="middle" dominant-baseline="central" font-family="${FONT}" font-size="${fs - 1}" fill="${INK}">${esc(ny)}</text>`;
      s += colorBar(W - 110, 80, 260, zlo, zhi, ny, fs);
    } else {
      W = 680; const mL = 86, mT = 24, PW = 440, PH = 400; H = mT + PH + 74;
      const X = a => mL + (a - lo1) / (hi1 - lo1) * PW, Y = b => mT + PH - (b - lo2) / (hi2 - lo2) * PH, cw = PW / (N - 1), ch = PH / (N - 1);
      for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) s += `<rect x="${(X(gx[i]) - cw / 2).toFixed(1)}" y="${(Y(gy[j]) - ch / 2).toFixed(1)}" width="${(cw + .6).toFixed(1)}" height="${(ch + .6).toFixed(1)}" fill="${rampColor((Z[j][i] - zlo) / (zhi - zlo))}"/>`;
      s = `<clipPath id="pc"><rect x="${mL}" y="${mT}" width="${PW}" height="${PH}"/></clipPath><g clip-path="url(#pc)">${s}`;
      const lv = niceTicks(Math.min(...zAll), Math.max(...zAll), 8);
      lv.t.forEach(L => { contourSegs(Z, gx, gy, L).forEach(([a, b]) => { s += `<path d="M${X(a[0]).toFixed(1)},${Y(a[1]).toFixed(1)} L${X(b[0]).toFixed(1)},${Y(b[1]).toFixed(1)}" stroke="#fff" stroke-opacity=".75" stroke-width="1"/>`; }); });
      s += '</g>';
      // label each contour once, at its segment nearest the plot centre
      lv.t.forEach(L => { const sg = contourSegs(Z, gx, gy, L).map(q => q[0]).filter(p => X(p[0]) > mL + 22 && X(p[0]) < mL + PW - 22 && Y(p[1]) > mT + 14 && Y(p[1]) < mT + PH - 14); if (!sg.length) return; const m = sg.reduce((b2, p) => Math.hypot(X(p[0]) - mL - PW / 2, Y(p[1]) - mT - PH / 2) < Math.hypot(X(b2[0]) - mL - PW / 2, Y(b2[1]) - mT - PH / 2) ? p : b2); s += txt(X(m[0]), Y(m[1]), fmtTick(L, lv.step), { fs: fs - 5, fill: (L - zlo) / (zhi - zlo) > .6 ? INK : '#fff' }); });
      if (o.pts) R.forEach(r => { s += `<circle cx="${X(r[0]).toFixed(1)}" cy="${Y(r[1]).toFixed(1)}" r="4.5" fill="#111" stroke="#fff" stroke-width="1.2"/>`; });
      if (stat && stat.inside) { const x = X(stat.x1), y = Y(stat.x2); s += `<path d="M${x - 8},${y - 8} L${x + 8},${y + 8} M${x - 8},${y + 8} L${x + 8},${y - 8}" stroke="#fff" stroke-width="5"/><path d="M${x - 8},${y - 8} L${x + 8},${y + 8} M${x - 8},${y + 8} L${x + 8},${y - 8}" stroke="#d0302a" stroke-width="2.6"/>`; }
      const xt = niceTicks(lo1, hi1), yt = niceTicks(lo2, hi2);
      const xT = xt.t.filter(v => v >= lo1 - 1e-9 && v <= hi1 + 1e-9), yT = yt.t.filter(v => v >= lo2 - 1e-9 && v <= hi2 + 1e-9);
      s += `<rect x="${mL}" y="${mT}" width="${PW}" height="${PH}" fill="none" stroke="${INK}" stroke-width="1.4"/>`;
      s += yAxis(Y, yT, yt.step, mL, mT, PH, n2, fs) + xAxis(X, xT, xt.step, mL, mT, PH, mL + PW, 0, n1, fs);
      s += colorBar(mL + PW + 28, mT + 20, PH - 40, zlo, zhi, ny, fs);
    }
    const svg = svgWrap(W, H, s, `${ny} response surface`);
    const names = quad ? ['Intercept', n1, n2, `${n1}²`, `${n2}²`, `${n1} × ${n2}`] : ['Intercept', n1, n2, `${n1} × ${n2}`];
    let html = table(['Term (coded units)', 'Coefficient', 'SE', 't', 'p', ''], fit.b.map((b, j) => [names[j], f3(b), f3(fit.se[j]), fit.t[j].toFixed(2), fp(fit.p[j]), j ? S.stars(fit.p[j]) : '']));
    const sr = [['R²', fit.r2.toFixed(3)], ['Adjusted R²', fit.adj.toFixed(3)], ['Model F', `F(${fit.k - 1}, ${fit.df}) = ${fit.F.toFixed(2)}, ${S.fmtP(fit.pF)}`], ['Runs', fit.n]];
    if (stat) sr.push(['Stationary point', `${stat.kind} at ${n1} = ${f3(stat.x1)}, ${n2} = ${f3(stat.x2)}; predicted ${ny} = ${f3(stat.y)}${stat.inside ? '' : ' (outside the tested range)'}`]);
    html += table(['Model', 'Value'], sr);
    let m = `A ${quad ? 'second-order (full quadratic) model' : 'first-order model with interaction'} was fitted to ${ny} by least squares, with ${n1} and ${n2} coded from −1 to +1 across their tested ranges (R² = ${fit.r2.toFixed(3)}, adjusted R² = ${fit.adj.toFixed(3)}; F(${fit.k - 1}, ${fit.df}) = ${fit.F.toFixed(2)}, ${S.fmtP(fit.pF)}). ${o.view === '3d' ? 'The surface shows' : 'Colours and contours show'} the predicted ${ny}${o.pts ? '; black points are the measured runs' : ''}.`;
    if (stat) m += ` The fitted surface has a ${stat.kind} at ${n1} = ${f3(stat.x1)} and ${n2} = ${f3(stat.x2)} (predicted ${f3(stat.y)})${stat.inside ? (o.view === '3d' ? '' : ', marked ×') : ', outside the tested range'}.`;
    return { svg, warn: fit.df < 3 ? 'Few runs are left for estimating error; add replicate centre points if you can.' : '', head: `R² = ${fit.r2.toFixed(3)}`, html, methods: m, fname: `${ny} response surface` };
  }
};

/* ---------- UMAP ---------- */
MODES.umap = {
  name: 'UMAP plot', group: 'Research plots',
  hint: 'UMAP coordinates you already have (from Seurat, Scanpy or similar): UMAP 1, UMAP 2, then a cluster or cell-type column, or a number such as a gene’s expression. One row per cell. This page draws the plot; it doesn’t run UMAP.',
  examples: [{ label: 'Cell types', set: { lab: true }, data: EXAMPLES.umap }, { label: 'Gene expression', set: {}, data: EXAMPLES.umap_expr }],
  controls: [
    { id: 'size', label: 'Point size', type: 'select', options: [['auto', 'Automatic'], ['s', 'Small'], ['m', 'Medium'], ['l', 'Large']] },
    { id: 'lab', label: 'Label clusters on the plot', type: 'check' },
    { id: 'leg', label: 'Show legend', type: 'check' }
  ],
  defaults: { leg: true, lab: true },
  render(text, o) {
    const { head, rows } = parseTable(text);
    const data = rows.filter(r => isNum(r[0]) && isNum(r[1]));
    if (data.length < 3) return { warn: 'Paste two coordinate columns and, optionally, a cluster or value column.' };
    const has3 = data.some(r => (r[2] ?? '') !== ''), cont = has3 && data.every(r => isNum(r[2]) || r[2] === '' || r[2] == null) && new Set(data.map(r => r[2])).size > 12;
    const pts = data.map(r => ({ x: toNum(r[0]), y: toNum(r[1]), g: has3 ? (cont ? (isNum(r[2]) ? toNum(r[2]) : 0) : String(r[2] || 'Unassigned')) : 'All cells' }));
    const n = pts.length, r = o.size === 's' ? 1.6 : o.size === 'm' ? 3 : o.size === 'l' ? 4.5 : n > 20000 ? 1 : n > 5000 ? 1.6 : n > 1000 ? 2.6 : 4;
    const cats = cont ? [] : [...new Set(pts.map(p => p.g))].sort((a, b) => { const na = parseFloat(a), nb = parseFloat(b); return isFinite(na) && isFinite(nb) ? na - nb : String(a).localeCompare(String(b)); });
    const colOf = cont ? null : Object.fromEntries(cats.map((c, i) => [c, CAT[i % CAT.length]]));
    const legW = !cont && o.leg ? Math.min(220, 40 + Math.max(...cats.map(c => c.length)) * 8) : cont ? 110 : 0;
    const fs = 17, PW = 520, PH = 520, mL = 30, mT = 20, W = mL + PW + 20 + legW, H = mT + PH + 50;
    const xs = pts.map(p => p.x), ys = pts.map(p => p.y), x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
    const sc = Math.min(PW / (x1 - x0 || 1), PH / (y1 - y0 || 1)) * .94, ox = mL + PW / 2 - (x0 + x1) / 2 * sc, oy = mT + PH / 2 + (y0 + y1) / 2 * sc;
    const X = v => ox + v * sc, Y = v => oy - v * sc;
    let s = '';
    let vmax = 1;
    if (cont) { vmax = Math.max(...pts.map(p => p.g)) || 1; pts.sort((a, b) => a.g - b.g); }
    const greys = '#d9d9d9';
    pts.forEach(p => { const c = cont ? (p.g > 0 ? rampColor(.08 + .92 * p.g / vmax) : greys) : colOf[p.g]; s += `<circle cx="${X(p.x).toFixed(1)}" cy="${Y(p.y).toFixed(1)}" r="${r}" fill="${c}"${cont ? '' : ' fill-opacity=".85"'}/>`; });
    if (!cont && o.lab && cats.length > 1) cats.forEach(c => {
      const q = pts.filter(p => p.g === c), mx = median(q.map(p => p.x)), my = median(q.map(p => p.y));
      s += `<text x="${X(mx)}" y="${Y(my)}" text-anchor="middle" dominant-baseline="central" font-family="${FONT}" font-size="${fs - 2}" font-weight="600" fill="${INK}" stroke="#fff" stroke-width="4" paint-order="stroke">${esc(c)}</text>`;
    });
    // UMAP-style corner axes
    const ax = mL + 4, ay = mT + PH + 8;
    s += `<path d="M${ax},${ay - 60} V${ay} H${ax + 60}" fill="none" stroke="${INK}" stroke-width="1.6"/><path d="M${ax - 4},${ay - 54} L${ax},${ay - 62} L${ax + 4},${ay - 54} M${ax + 54},${ay - 4} L${ax + 62},${ay} L${ax + 54},${ay + 4}" fill="none" stroke="${INK}" stroke-width="1.6"/>`;
    s += txt(ax + 30, ay + 16, head[0] ? head[0].replace(/_/g, ' ') : 'UMAP 1', { fs: fs - 4 }) + `<text transform="translate(${ax - 12},${ay - 30}) rotate(-90)" text-anchor="middle" dominant-baseline="central" font-family="${FONT}" font-size="${fs - 4}" fill="${INK}">${esc(head[1] ? head[1].replace(/_/g, ' ') : 'UMAP 2')}</text>`;
    if (!cont && o.leg && cats.length > 1) cats.forEach((c, i) => { const ly = mT + 14 + i * 24; s += `<circle cx="${mL + PW + 30}" cy="${ly}" r="6" fill="${colOf[c]}"/>` + txt(mL + PW + 44, ly, c, { a: 'start', fs: fs - 3 }); });
    if (cont) {
      const bx = mL + PW + 30, by = mT + 40, bh = 200;
      s += `<defs><linearGradient id="ug" x1="0" y1="1" x2="0" y2="0">${VIRIDIS.map((c, i) => `<stop offset="${i / 9}" stop-color="${c}"/>`).join('')}</linearGradient></defs><rect x="${bx}" y="${by}" width="14" height="${bh}" fill="url(#ug)"/>`;
      s += txt(bx + 20, by, f3(vmax), { a: 'start', fs: fs - 4 }) + txt(bx + 20, by + bh, '0', { a: 'start', fs: fs - 4 }) + txt(bx, by - 18, head[2] || 'Value', { a: 'start', fs: fs - 3, w: 600 });
    }
    const svg = svgWrap(W, H, s, 'UMAP plot');
    let html;
    if (cont) { const pos = pts.filter(p => p.g > 0).length; html = table(['Cells', 'Expressing (value > 0)', 'Maximum', 'Mean in expressing cells'], [[n, `${pos} (${(pos / n * 100).toFixed(1)}%)`, f3(vmax), f3(S.mean(pts.filter(p => p.g > 0).map(p => p.g)) || 0)]]); }
    else html = table(['Cluster', 'Cells', '% of cells'], cats.map(c => { const k = pts.filter(p => p.g === c).length; return [c, k, (k / n * 100).toFixed(1)]; }).concat([['Total', n, '100.0']]));
    const m = cont ? `UMAP embedding of ${n.toLocaleString('en')} cells coloured by ${head[2] || 'value'}; cells with zero values are grey and are drawn beneath expressing cells.` : `UMAP embedding of ${n.toLocaleString('en')} cells${cats.length > 1 ? ` coloured by ${head[2] ? head[2].toLowerCase() : 'cluster'} (${cats.length} groups)` : ''}.`;
    return { svg, warn: '', head: '', html, methods: m + ' Coordinates were computed elsewhere and are plotted as supplied.', fname: 'umap' };
  }
};

/* ---------- genomic island map ---------- */
MODES.island = {
  name: 'Genomic island map', group: 'Research plots',
  hint: 'A gene table: name, start, end, strand (+ or −) and type. Add a row with type “Island” to shade a region. Optionally paste the region’s DNA sequence below it in FASTA format (a line starting with >) to add GC content and GC skew tracks.',
  examples: [{ label: 'Pathogenicity island', set: { win: '500' }, data: EXAMPLES.island }],
  controls: [
    { id: 'win', label: 'GC window', type: 'select', options: [['250', '250 bp'], ['500', '500 bp'], ['1000', '1 kb'], ['2000', '2 kb']] },
    { id: 'labs', label: 'Gene labels', type: 'select', options: [['fit', 'Where they fit'], ['all', 'All, angled'], ['none', 'None']] }
  ],
  defaults: { win: '500' },
  render(text, o) {
    const fi = text.search(/^>/m), tab = fi >= 0 ? text.slice(0, fi) : text, seq = fi >= 0 ? text.slice(fi).split('\n').filter(l => !l.startsWith('>')).join('').replace(/[^A-Za-z]/g, '').toUpperCase() : '';
    const { rows } = parseTable(tab);
    const feats = rows.filter(r => isNum(r[1]) && isNum(r[2])).map(r => ({ name: r[0] || '', a: Math.min(toNum(r[1]), toNum(r[2])), b: Math.max(toNum(r[1]), toNum(r[2])), st: /^(-|−|minus|r)/i.test((r[3] || '').trim()) ? -1 : 1, type: (r[4] || 'Gene').trim() || 'Gene' }));
    const isl = feats.filter(f => /island/i.test(f.type)), genes = feats.filter(f => !/island/i.test(f.type));
    if (!genes.length && !seq) return { warn: 'Paste a gene table (name, start, end, strand, type) to begin.' };
    const L0 = Math.min(1, ...feats.map(f => f.a)), L1 = Math.max(seq.length, ...feats.map(f => f.b));
    const types = [...new Set(genes.map(g => g.type))], tc = Object.fromEntries(types.map((t, i) => [t, /hypothetical|unknown/i.test(t) ? '#bdbdbd' : CAT[i % CAT.length]]));
    const fs = 15, W = 980, mL = 110, mR = 24, PW = W - mL - mR, X = v => mL + (v - L0) / (L1 - L0) * PW;
    const angled = o.labs === 'all', top = 40 + (angled ? 70 : 18);
    let y = top; let s = '';
    const yAxisTop = y - 26;
    // scale
    const kb = L1 - L0 > 20000 ? 1000 : 1, tk = niceTicks(L0 / kb, L1 / kb, 8);
    s += `<path d="M${mL},${yAxisTop} H${mL + PW}" stroke="${INK}" stroke-width="1.2"/>`;
    tk.t.filter(v => v * kb >= L0 - 1e-6 && v * kb <= L1 + 1e-6).forEach(v => { const x = X(v * kb); s += `<path d="M${x},${yAxisTop} V${yAxisTop - 6}" stroke="${INK}" stroke-width="1.2"/>` + txt(x, yAxisTop - 16, fmtTick(v, tk.step) + (kb > 1 ? ' kb' : ' bp'), { fs: fs - 2 }); });
    const laneP = y + 14, laneM = y + 52, aH = 16;
    const tracks = [];
    if (seq.length >= 200) tracks.push('gc', 'skew');
    const trackH = 90, Htot = laneM + 40 + tracks.length * (trackH + 26) + 30 + Math.ceil(types.length / 5) * 24;
    // island shading
    isl.forEach(f => { s += `<rect x="${X(f.a)}" y="${yAxisTop + 4}" width="${X(f.b) - X(f.a)}" height="${Htot - yAxisTop - 34 - Math.ceil(types.length / 5) * 24}" fill="#f2e6c9" opacity=".7"/>` + txt((X(f.a) + X(f.b)) / 2, yAxisTop + 14, f.name, { fs: fs - 2, w: 600 }); });
    s += txt(mL - 12, laneP, 'Genes (+)', { a: 'end', fs: fs - 2 }) + txt(mL - 12, laneM, 'Genes (−)', { a: 'end', fs: fs - 2 });
    s += `<path d="M${mL},${laneP} H${mL + PW} M${mL},${laneM} H${mL + PW}" stroke="#c8c8c8"/>`;
    genes.forEach(g => {
      const x1 = X(g.a), x2 = X(g.b), w = x2 - x1, cy = g.st > 0 ? laneP : laneM, hd = Math.min(10, w * .5);
      const d = g.st > 0 ? `M${x1},${cy - aH / 2} H${x2 - hd} L${x2},${cy} L${x2 - hd},${cy + aH / 2} H${x1} Z` : `M${x2},${cy - aH / 2} H${x1 + hd} L${x1},${cy} L${x1 + hd},${cy + aH / 2} H${x2} Z`;
      s += `<path d="${d}" fill="${tc[g.type]}" stroke="#333" stroke-width=".8"/>`;
      const it = /^[a-z]{3}[A-Z0-9]/.test(g.name);
      if (o.labs === 'fit' && g.name.length * 7.2 < w - 6) s += txt((x1 + x2) / 2, cy, g.name, { fs: fs - 4, fill: /hypothetical/i.test(g.type) ? INK : '#fff', it });
      if (angled) { const ly = g.st > 0 ? laneP - aH / 2 - 4 : laneM + aH / 2 + 4; s += `<text transform="translate(${(x1 + x2) / 2},${ly}) rotate(${g.st > 0 ? -45 : 45})" text-anchor="start" dominant-baseline="central" font-family="${FONT}" font-size="${fs - 4}"${it ? ' font-style="italic"' : ''} fill="${INK}">${esc(g.name)}</text>`; }
    });
    y = laneM + 40;
    let gcAll = NaN, gcIn = NaN, gcOut = NaN; const win = +o.win || 500;
    if (seq.length >= 200) {
      const w2 = Math.min(win, Math.floor(seq.length / 4)), step = Math.max(10, Math.round(w2 / 5)), gcv = [], skv = [];
      const cg = [0], cc = [0], ca = [0]; for (let i = 0; i < seq.length; i++) { cg.push(cg[i] + (seq[i] === 'G')); cc.push(cc[i] + (seq[i] === 'C')); ca.push(ca[i] + ('ACGT'.includes(seq[i]) ? 1 : 0)); }
      const gcOf = (a, b) => { const n = ca[b] - ca[a]; return n ? (cg[b] - cg[a] + cc[b] - cc[a]) / n * 100 : NaN; };
      for (let i = 0; i + w2 <= seq.length; i += step) { const g = cg[i + w2] - cg[i], c = cc[i + w2] - cc[i]; gcv.push([L0 + i + w2 / 2, gcOf(i, i + w2)]); skv.push([L0 + i + w2 / 2, g + c ? (g - c) / (g + c) : 0]); }
      gcAll = gcOf(0, seq.length);
      if (isl.length) { let inN = 0, inGC = 0; isl.forEach(f => { const a = Math.max(0, f.a - L0), b = Math.min(seq.length, f.b - L0 + 1); const n = ca[b] - ca[a]; inN += n; inGC += cg[b] - cg[a] + cc[b] - cc[a]; }); gcIn = inGC / inN * 100; gcOut = ((cg[seq.length] + cc[seq.length]) - inGC) / (ca[seq.length] - inN) * 100; }
      // GC track
      const gmin = Math.floor(Math.min(...gcv.map(v => v[1])) / 5) * 5, gmax = Math.ceil(Math.max(...gcv.map(v => v[1])) / 5) * 5, Yg = v => y + trackH - (v - gmin) / (gmax - gmin || 1) * trackH;
      s += txt(mL - 12, y + trackH / 2, 'GC (%)', { a: 'end', fs: fs - 2 });
      s += `<path d="M${mL},${y} V${y + trackH}" stroke="${INK}"/>` + [gmin, gmax].map(v => txt(mL - 4, Yg(v), String(v), { a: 'end', fs: fs - 5 })).join('');
      s += `<path d="M${mL},${Yg(gcAll)} H${mL + PW}" stroke="#777" stroke-dasharray="4 4"/>`;
      s += `<path d="${gcv.map((v, i) => `${i ? 'L' : 'M'}${X(v[0]).toFixed(1)},${Yg(v[1]).toFixed(1)}`).join('')}" fill="none" stroke="#3e4989" stroke-width="1.6"/>`;
      y += trackH + 26;
      const sm = Math.max(.05, ...skv.map(v => Math.abs(v[1]))), Ys = v => y + trackH / 2 - v / sm * trackH / 2;
      s += txt(mL - 12, y + trackH / 2, 'GC skew', { a: 'end', fs: fs - 2 }) + `<path d="M${mL},${y} V${y + trackH}" stroke="${INK}"/>` + txt(mL - 4, Ys(sm), '+' + sm.toFixed(2), { a: 'end', fs: fs - 5 }) + txt(mL - 4, Ys(-sm), '−' + sm.toFixed(2), { a: 'end', fs: fs - 5 });
      const base = Ys(0), area = sign => `M${X(skv[0][0])},${base}` + skv.map(v => `L${X(v[0]).toFixed(1)},${(sign * v[1] > 0 ? Ys(v[1]) : base).toFixed(1)}`).join('') + `L${X(skv[skv.length - 1][0])},${base}Z`;
      s += `<path d="${area(1)}" fill="#35b779"/><path d="${area(-1)}" fill="#b0648e"/><path d="M${mL},${base} H${mL + PW}" stroke="#555" stroke-width=".8"/>`;
      y += trackH + 26;
    }
    // legend
    types.forEach((t, i) => { const lx = mL + (i % 5) * 170, ly = y + 8 + Math.floor(i / 5) * 24; s += `<rect x="${lx}" y="${ly - 7}" width="22" height="14" fill="${tc[t]}" stroke="#333" stroke-width=".8"/>` + txt(lx + 30, ly, t, { a: 'start', fs: fs - 2 }); });
    const H = y + 16 + Math.ceil(types.length / 5) * 24;
    const svg = svgWrap(W, H, s, 'Genomic island map');
    const rowsT = isl.map(f => [f.name, f.a.toLocaleString('en'), f.b.toLocaleString('en'), `${((f.b - f.a + 1) / 1000).toFixed(1)} kb`, genes.filter(g => g.a >= f.a && g.b <= f.b).length]);
    let html = (isl.length ? table(['Island', 'Start', 'End', 'Length', 'Genes inside'], rowsT) : '')
      + table(['Gene type', 'Genes', ...(isl.length ? ['Inside island'] : [])], types.map(t => [t, genes.filter(g => g.type === t).length, ...(isl.length ? [genes.filter(g => g.type === t && isl.some(f => g.a >= f.a && g.b <= f.b)).length] : [])]));
    if (isFinite(gcAll)) html += table(['Sequence', 'GC content'], [['Whole region', gcAll.toFixed(1) + '%']].concat(isl.length ? [['Island', gcIn.toFixed(1) + '%'], ['Rest of region', gcOut.toFixed(1) + '%']] : []));
    let m = `Genes are drawn to scale as arrows on their coding strand and coloured by type${isl.length ? '; the shaded area marks the genomic island' : ''}.`;
    if (isFinite(gcAll)) m += ` GC content and GC skew, (G − C)/(G + C), were calculated in ${Math.min(win, Math.floor(seq.length / 4))}-bp windows moved in ${Math.max(10, Math.round(Math.min(win, Math.floor(seq.length / 4)) / 5))}-bp steps; the dashed line is the region’s mean GC content (${gcAll.toFixed(1)}%)${isl.length ? `, against ${gcIn.toFixed(1)}% inside the island` : ''}.`;
    return { svg, warn: '', head: isl.length && isFinite(gcIn) ? `Island GC ${gcIn.toFixed(1)}% vs ${gcOut.toFixed(1)}% outside` : '', html, methods: m, fname: 'genomic island' };
  }
};

/* ---------- circular phylogeny ---------- */
function parseNewick(str) {
  let i = 0; const s = str.trim();
  const ws = () => { while (i < s.length && /\s/.test(s[i])) i++; };
  const label = () => { ws(); if (s[i] === "'") { let j = s.indexOf("'", i + 1); const l = s.slice(i + 1, j); i = j + 1; return l; } let j = i; while (j < s.length && !/[:,();\[]/.test(s[j])) j++; const l = s.slice(i, j).trim().replace(/_/g, ' '); i = j; return l; };
  function node() {
    ws(); const n = { children: [], name: '', len: null };
    if (s[i] === '(') { i++; n.children.push(node()); ws(); while (s[i] === ',') { i++; n.children.push(node()); ws(); } if (s[i] !== ')') throw new Error('Missing )'); i++; }
    n.name = label(); ws();
    if (s[i] === '[') { const j = s.indexOf(']', i); i = j + 1; ws(); }
    if (s[i] === ':') { i++; ws(); let j = i; while (j < s.length && /[0-9eE.+\-]/.test(s[j])) j++; n.len = parseFloat(s.slice(i, j)); i = j; ws(); if (s[i] === '[') { const k = s.indexOf(']', i); i = k + 1; ws(); } }
    return n;
  }
  const root = node(); ws(); if (s[i] === ';') i++;
  return root;
}
MODES.phylo = {
  name: 'Phylogenetic tree', group: 'Research plots',
  hint: 'Paste a tree in Newick format (from IQ-TREE, RAxML, MEGA, BEAST and so on). To colour clades, add lines below it with a tip name, a tab, and a group name.',
  examples: [{ label: 'Bacterial isolates', set: { layout: 'circ', bl: 'use', sup: true }, data: EXAMPLES.tree }],
  controls: [
    { id: 'layout', label: 'Layout', type: 'select', options: [['circ', 'Circular'], ['rect', 'Rectangular']] },
    { id: 'bl', label: 'Branch lengths', type: 'select', options: [['use', 'Use branch lengths'], ['clado', 'Ignore (cladogram)']] },
    { id: 'sup', label: 'Mark well-supported nodes (≥ 70%)', type: 'check', full: true }
  ],
  defaults: { sup: true },
  render(text, o) {
    const semi = text.indexOf(';'), treeTxt = semi >= 0 ? text.slice(0, semi + 1) : text.split('\n')[0];
    let root; try { root = parseNewick(treeTxt.replace(/\n/g, '')); } catch (e) { return { warn: 'This doesn’t read as a Newick tree. It should look like ((A:0.1,B:0.2):0.05,C:0.3);' }; }
    const ann = {}; (semi >= 0 ? text.slice(semi + 1) : '').split('\n').forEach(l => { const p = l.split(/\t|,(?=[^,]*$)/); if (p.length >= 2 && p[0].trim()) ann[p[0].trim().replace(/_/g, ' ')] = p[1].trim(); });
    const tips = []; let hasLen = false;
    (function walk(n, d, depth) { n.d = d; n.depth = depth; if (n.len != null) hasLen = true; if (!n.children.length) { n.idx = tips.length; tips.push(n); } n.children.forEach(c => walk(c, d + (c.len ?? 0), depth + 1)); })(root, 0, 0);
    if (tips.length < 3) return { warn: 'The tree needs at least three tips.' };
    const useLen = o.bl === 'use' && hasLen;
    (function h(n) { n.h = n.children.length ? 1 + Math.max(...n.children.map(h)) : 0; return n.h; })(root);
    const maxD = useLen ? Math.max(...tips.map(t => t.d)) : root.h;
    const pos = n => useLen ? n.d / maxD : (root.h - n.h) / root.h;
    (function ang(n) { if (n.children.length) { n.children.forEach(ang); n.k = (n.children[0].k + n.children[n.children.length - 1].k) / 2; } else n.k = n.idx; })(root);
    const groups = [...new Set(tips.map(t => ann[t.name]).filter(Boolean))], gc = Object.fromEntries(groups.map((g, i) => [g, CAT[i % CAT.length]]));
    const sup = []; (function w(n) { if (n.children.length && n !== root && n.name && isNum(n.name)) sup.push(toNum(n.name)); n.children.forEach(w); })(root);
    const supScale = sup.length && Math.max(...sup) <= 1 ? 1 : 100;
    const fs = 14, labLen = Math.max(...tips.map(t => t.name.length)) * 7.4, nT = tips.length;
    let s = '', W, H;
    const strokeOf = n => { const g = new Set(); (function c(m) { if (!m.children.length) g.add(ann[m.name] || ''); m.children.forEach(c); })(n); return g.size === 1 && [...g][0] ? gc[[...g][0]] : '#333'; };
    const supDot = (x, y, n) => (o.sup && n !== root && n.children.length && isNum(n.name) && toNum(n.name) >= 0.7 * supScale) ? `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="3.2" fill="#111"/>` : '';
    const scaleBar = (x, y, pxPerUnit) => { if (!useLen) return ''; const t = niceTicks(0, maxD / 4, 1).t; const v = t[1] || t[0] || maxD / 5, w = v * pxPerUnit; return `<path d="M${x},${y} H${x + w}" stroke="${INK}" stroke-width="1.6"/>` + txt(x + w / 2, y + 14, String(+v.toPrecision(2)), { fs: fs - 2 }); };
    if (o.layout === 'rect') {
      const rowH = Math.max(14, Math.min(22, 600 / nT)), mL = 20, mT = 20, PW = 520, ringW = groups.length ? 18 : 0;
      W = mL + PW + 10 + ringW + 10 + labLen + 20 + (groups.length ? 160 : 0); H = mT + nT * rowH + 50;
      const X = n => mL + pos(n) * PW, Y = k => mT + k * rowH + rowH / 2;
      (function draw(n) {
        if (!n.children.length) return;
        const ys = n.children.map(c => Y(c.k)); s += `<path d="M${X(n)},${Math.min(...ys)} V${Math.max(...ys)}" stroke="${strokeOf(n)}" stroke-width="1.6"/>`;
        n.children.forEach(c => { s += `<path d="M${X(n)},${Y(c.k)} H${X(c)}" stroke="${strokeOf(c)}" stroke-width="1.6"/>`; draw(c); });
        s += supDot(X(n), Y(n.k), n);
      })(root);
      tips.forEach(t => { const x = X(t), y = Y(t.k); if (mL + PW - x > 2) s += `<path d="M${x + 3},${y} H${mL + PW + 6}" stroke="#bbb" stroke-dasharray="1 3"/>`; if (groups.length) s += `<rect x="${mL + PW + 10}" y="${y - rowH / 2}" width="${ringW}" height="${rowH}" fill="${gc[ann[t.name]] || '#fff'}"/>`; s += txt(mL + PW + 20 + ringW, y, t.name, { a: 'start', fs, it: /^[A-Z][a-z]+ [a-z]+/.test(t.name) }); });
      s += scaleBar(mL, H - 26, PW / maxD);
      groups.forEach((g, i) => { const lx = W - 150, ly = mT + 10 + i * 22; s += `<rect x="${lx}" y="${ly - 7}" width="14" height="14" fill="${gc[g]}"/>` + txt(lx + 22, ly, g, { a: 'start', fs }); });
    } else {
      const Rt = Math.max(170, Math.min(330, nT * 6)), ringW = groups.length ? 14 : 0, pad = 10 + ringW + 8 + labLen + 16, legW = groups.length ? 170 : 0;
      W = 2 * (Rt + pad) + legW; H = 2 * (Rt + pad) + 30; const cx = Rt + pad, cy = Rt + pad;
      const span = 2 * Math.PI * (1 - 1 / (nT + 2)), A = k => -Math.PI / 2 + span * k / nT + span / nT / 2, R = n => pos(n) * Rt;
      const P = (r, a) => [cx + r * Math.cos(a), cy + r * Math.sin(a)];
      (function draw(n) {
        if (!n.children.length) return;
        const a0 = A(n.children[0].k), a1 = A(n.children[n.children.length - 1].k), r = R(n);
        if (r > 0.5) { const p0 = P(r, a0), p1 = P(r, a1); s += `<path d="M${p0[0].toFixed(1)},${p0[1].toFixed(1)} A${r.toFixed(1)},${r.toFixed(1)} 0 ${a1 - a0 > Math.PI ? 1 : 0} 1 ${p1[0].toFixed(1)},${p1[1].toFixed(1)}" fill="none" stroke="${strokeOf(n)}" stroke-width="1.6"/>`; }
        n.children.forEach(c => { const p = P(r, A(c.k)), q = P(R(c), A(c.k)); s += `<path d="M${p[0].toFixed(1)},${p[1].toFixed(1)} L${q[0].toFixed(1)},${q[1].toFixed(1)}" stroke="${strokeOf(c)}" stroke-width="1.6"/>`; draw(c); });
        const pn = P(r, A(n.k)); s += supDot(pn[0], pn[1], n);
      })(root);
      const step = span / nT;
      tips.forEach(t => {
        const a = A(t.k), r = R(t); if (Rt - r > 2) { const p = P(r + 3, a), q = P(Rt + 6, a); s += `<path d="M${p[0].toFixed(1)},${p[1].toFixed(1)} L${q[0].toFixed(1)},${q[1].toFixed(1)}" stroke="#bbb" stroke-dasharray="1 3"/>`; }
        if (groups.length && gc[ann[t.name]]) { const r0 = Rt + 10, r1 = r0 + ringW, b0 = a - step / 2, b1 = a + step / 2, p = [P(r0, b0), P(r1, b0), P(r1, b1), P(r0, b1)]; s += `<path d="M${p[0]}L${p[1]}A${r1},${r1} 0 0 1 ${p[2]}L${p[3]}A${r0},${r0} 0 0 0 ${p[0]}Z" fill="${gc[ann[t.name]]}"/>`; }
        const deg = a * 180 / Math.PI, flip = Math.cos(a) < 0, lp = P(Rt + 10 + ringW + 8, a);
        s += `<text transform="translate(${lp[0].toFixed(1)},${lp[1].toFixed(1)}) rotate(${(flip ? deg + 180 : deg).toFixed(1)})" text-anchor="${flip ? 'end' : 'start'}" dominant-baseline="central" font-family="${FONT}" font-size="${fs}" fill="${INK}">${esc(t.name)}</text>`;
      });
      s += scaleBar(20, H - 30, Rt / maxD);
      groups.forEach((g, i) => { const lx = 2 * (Rt + pad) + 10, ly = 30 + i * 22; s += `<rect x="${lx}" y="${ly - 7}" width="14" height="14" fill="${gc[g]}"/>` + txt(lx + 22, ly, g, { a: 'start', fs }); });
    }
    if (o.sup && sup.length) s += `<circle cx="${W - (groups.length ? 160 : 150)}" cy="${H - 18}" r="3.2" fill="#111"/>` + txt(W - (groups.length ? 150 : 140), H - 18, `Support ≥ ${supScale === 1 ? '0.7' : '70'}`, { a: 'start', fs: fs - 2 });
    const svg = svgWrap(W, H, s, 'Phylogenetic tree');
    const rtt = tips.map(t => t.d);
    const html = table(['Tree', 'Value'], [['Tips', nT], ['Internal nodes with support values', sup.length], ...(hasLen ? [['Maximum root-to-tip distance', f3(Math.max(...rtt))], ['Mean root-to-tip distance', f3(S.mean(rtt))]] : [])])
      + (groups.length ? table(['Group', 'Tips'], groups.map(g => [g, tips.filter(t => ann[t.name] === g).length]).concat([['Not assigned', tips.filter(t => !ann[t.name]).length]]).filter(r => r[1])) : '');
    const unmatched = Object.keys(ann).filter(k => !tips.some(t => t.name === k));
    let m = `${o.layout === 'rect' ? 'Rectangular' : 'Circular'} ${useLen ? 'phylogram' : 'cladogram'} of ${nT} tips; ${useLen ? 'branch lengths are drawn to scale (scale bar in the tree’s units, usually substitutions per site)' : 'branch lengths are not drawn to scale'}.`;
    if (groups.length) m += ' Tips and branches are coloured by group; a branch is coloured when every tip beneath it belongs to one group.';
    if (o.sup && sup.length) m += ` Black dots mark nodes with support ≥ ${supScale === 1 ? '0.7' : '70%'}.`;
    m += ' The tree is drawn as supplied, with its existing rooting.';
    return { svg, warn: (o.bl === 'use' && !hasLen ? 'This tree has no branch lengths, so it’s drawn as a cladogram. ' : '') + (unmatched.length ? `${unmatched.length} group label${unmatched.length > 1 ? 's' : ''} didn’t match a tip name (for example “${unmatched[0]}”).` : ''), head: `${nT} tips`, html, methods: m, fname: 'phylogenetic tree' };
  }
};
