/* Two-way ANOVA with grouped bars. Data in long format: factor A, factor B, value. */

/* Fit a linear model by least squares; returns residual sum of squares and the coefficient covariance pieces. */
function lmRSS(X, y) {
  const k = X[0].length, XtX = Array.from({ length: k }, (_, a) => Array.from({ length: k }, (_, b) => X.reduce((s, r) => s + r[a] * r[b], 0)));
  const iv = matInv(XtX); if (!iv) return null;
  const Xty = Array.from({ length: k }, (_, a) => X.reduce((s, r, i) => s + r[a] * y[i], 0)), b = iv.map(r => r.reduce((s, v, j) => s + v * Xty[j], 0));
  return X.reduce((s, r, i) => s + (y[i] - r.reduce((t, v, j) => t + v * b[j], 0)) ** 2, 0);
}

/* Type III two-way ANOVA (sum-to-zero coding). rows: [{a, b, v}] with level indices. */
function twoWay(rows, na, nb, inter = true) {
  const y = rows.map(r => r.v), N = y.length;
  const eff = (i, n) => Array.from({ length: n - 1 }, (_, j) => i === n - 1 ? -1 : i === j ? 1 : 0);
  const cols = r => { const A = eff(r.a, na), B = eff(r.b, nb), AB = inter ? A.flatMap(p => B.map(q => p * q)) : []; return { A, B, AB }; };
  const make = drop => rows.map(r => { const c = cols(r); return [1, ...(drop === 'A' ? [] : c.A), ...(drop === 'B' ? [] : c.B), ...(drop === 'AB' ? [] : c.AB)]; });
  const full = make(null), rss = lmRSS(full, y); if (rss == null) return null;
  const dfE = N - full[0].length, mse = rss / dfE;
  const term = (key, df) => { const r2 = lmRSS(make(key), y); const ss = r2 - rss, F = (ss / df) / mse; return { ss, df, ms: ss / df, F, p: S.fUpper(F, df, dfE) }; };
  const out = { A: term('A', na - 1), B: term('B', nb - 1), dfE, mse, rss, N };
  if (inter) out.AB = term('AB', (na - 1) * (nb - 1));
  return out;
}

/* read long-format data: first text column = factor A, second = factor B, first numeric column = value */
function readLong(text) {
  const { head, rows } = parseTable(text);
  if (!rows.length) return null;
  const k = Math.max(...rows.map(r => r.length));
  const numCol = [...Array(k).keys()].filter(j => rows.filter(r => isNum(r[j])).length >= rows.length * .6);
  const txtCol = [...Array(k).keys()].filter(j => !numCol.includes(j));
  if (txtCol.length < 2 || !numCol.length) return null;
  const [ja, jb] = txtCol, jv = numCol[0], la = [], lb = [], out = [];
  for (const r of rows) {
    const a = (r[ja] || '').trim(), b = (r[jb] || '').trim(); if (!a || !b || !isNum(r[jv])) continue;
    if (!la.includes(a)) la.push(a); if (!lb.includes(b)) lb.push(b);
    out.push({ a: la.indexOf(a), b: lb.indexOf(b), v: toNum(r[jv]) });
  }
  return { rows: out, la, lb, nameA: head[ja] || 'Factor A', nameB: head[jb] || 'Factor B', nameV: head[jv] || '' };
}

/* within-cluster comparisons with pooled error from the ANOVA, Holm-corrected */
function simpleEffects(cells, la, lb, fit, comp, within) {
  const pairs = [], outer = within === 'a' ? la : lb, inner = within === 'a' ? lb : la;
  const cell = (o, i) => within === 'a' ? cells[o][i] : cells[i][o];
  outer.forEach((_, o) => {
    const idx = inner.map((_, i) => i).filter(i => cell(o, i).n > 0);
    for (const i of idx) for (const j of idx) {
      if (j <= i || (comp === 'ctrl' && i !== idx[0])) continue;
      const c1 = cell(o, i), c2 = cell(o, j), diff = c2.mean - c1.mean, se = Math.sqrt(fit.mse * (1 / c1.n + 1 / c2.n)), t = diff / se;
      pairs.push({ o, i, j, diff, se, t, df: fit.dfE, p: S.tTwoSided(Math.abs(t), fit.dfE), lo: diff - S.tQuantile(0.05, fit.dfE) * se, hi: diff + S.tQuantile(0.05, fit.dfE) * se });
    }
  });
  const adj = S.holm(pairs.map(p => p.p)); pairs.forEach((p, k) => p.padj = adj[k]);
  return pairs;
}

function groupedFig(d, cells, pairs, opt) {
  const { la, lb } = d, na = la.length, nb = lb.length, col = PALS[opt.pal] || PALS.muted, fs = 17;
  const bw = Math.min(54, 200 / nb), gap = 8, clusterW = nb * bw + (nb - 1) * gap, band = clusterW + 56;
  const legendW = Math.max(...lb.map(s => s.length)) * 9 + 40;
  const mL = 86, mR = 18 + legendW, W = mL + na * band + mR;
  const all = d.rows.map(r => r.v), showErr = opt.style !== 'box';
  let ymax = Math.max(...all, ...cells.flat().filter(c => c.n).map(c => c.mean + (showErr ? (errOf(c, opt.err) || 0) : 0)));
  let ymin = Math.min(0, ...all);
  if (opt.style !== 'bar') { const lo = Math.min(...all); ymin = lo - (ymax - lo) * .12; if (lo >= 0 && ymin < 0) ymin = 0; }
  const shown = pairs.filter(p => opt.ns || p.padj < 0.05);
  // stack brackets per cluster
  const byO = {}; let maxL = 0;
  for (const p of shown.sort((a, b) => (a.j - a.i) - (b.j - b.i))) { const L = (byO[p.o] = byO[p.o] || []); let l = 0; while (L[l] && L[l].some(q => !(p.j < q.i || p.i > q.j))) l++; (L[l] = L[l] || []).push(p); p.L = l; maxL = Math.max(maxL, l + 1); }
  const inner = opt.within === 'a' ? nb : na;
  const nameLines = la.map(s => wrapWords(s, Math.max(8, Math.floor(band / (fs * .55)))));
  const maxLines = Math.max(...nameLines.map(l => l.length));
  const mT = 24 + maxL * 30, PH = 330, mB = 26 + maxLines * fs * 1.25 + (opt.xlab ? 30 : 0), H = mT + PH + mB;
  const { t: ticks, step } = niceTicks(ymin, ymax + (ymax - ymin) * .03), y0 = ticks[0], y1 = ticks[ticks.length - 1];
  const Y = v => mT + PH - (v - y0) / (y1 - y0) * PH, cx = a => mL + band * (a + .5), X = (a, b) => cx(a) - clusterW / 2 + bw / 2 + b * (bw + gap);
  let s = `<path d="M${mL},${mT + PH} H${W - mR}" stroke="${INK}" stroke-width="1.6" fill="none"/>` + yAxis(Y, ticks, step, mL, mT, PH, opt.ylab, fs);
  if (y0 < 0 && y1 > 0) s += `<path d="M${mL},${Y(0)} H${W - mR}" stroke="${INK}" stroke-width="1" stroke-dasharray="3 3"/>`;
  for (let a = 0; a < na; a++) for (let b = 0; b < nb; b++) {
    const c = cells[a][b]; if (!c.n) continue; const x = X(a, b), k = col[b % col.length], e = errOf(c, opt.err);
    if (opt.style === 'bar') { const b0 = Y(Math.max(0, y0)); s += `<rect x="${x - bw / 2}" y="${Math.min(Y(c.mean), b0)}" width="${bw}" height="${Math.abs(b0 - Y(c.mean))}" fill="${k}" fill-opacity=".25" stroke="${k}" stroke-width="2"/>`; }
    if (opt.style === 'box') {
      const v = [...c.vals].sort((p, q) => p - q), iqr = c.q3 - c.q1, lo = v.find(t => t >= c.q1 - 1.5 * iqr), hi = [...v].reverse().find(t => t <= c.q3 + 1.5 * iqr);
      s += `<path d="M${x},${Y(lo)} V${Y(c.q1)} M${x},${Y(c.q3)} V${Y(hi)}" stroke="${k}" stroke-width="2"/><rect x="${x - bw / 2}" y="${Y(c.q3)}" width="${bw}" height="${Math.max(0, Y(c.q1) - Y(c.q3))}" fill="${k}" fill-opacity=".25" stroke="${k}" stroke-width="2"/><path d="M${x - bw / 2},${Y(c.median)} H${x + bw / 2}" stroke="${k}" stroke-width="3"/>`;
    }
    const r = Math.min(4.6, bw / 7), pys = c.vals.map(Y), off = swarm(pys, r);
    pys.forEach((py, q) => { s += `<circle cx="${(x + Math.max(-bw * .4, Math.min(bw * .4, off[q]))).toFixed(1)}" cy="${py.toFixed(1)}" r="${r}" fill="${k}" stroke="#fff" stroke-width="1"/>`; });
    if (showErr && isFinite(e)) { const cw = bw * .28; s += `<path d="M${x},${Y(c.mean - e)} V${Y(c.mean + e)} M${x - cw},${Y(c.mean + e)} H${x + cw}${opt.style === 'bar' ? '' : ` M${x - cw},${Y(c.mean - e)} H${x + cw}`}" stroke="${INK}" stroke-width="1.8"/>`; if (opt.style === 'dot') s += `<path d="M${x - bw * .42},${Y(c.mean)} H${x + bw * .42}" stroke="${INK}" stroke-width="2.6"/>`; }
  }
  nameLines.forEach((ls, a) => ls.forEach((l, q) => { s += txt(cx(a), mT + PH + 18 + q * fs * 1.25, l, { b: 'hanging', fs: fs - 1 }); }));
  if (opt.xlab) s += txt(mL + (W - mL - mR) / 2, mT + PH + 26 + maxLines * fs * 1.25 + 10, opt.xlab, { fs });
  // brackets: within cluster (pairs of B inside A) or across clusters (pairs of A inside B)
  for (const p of shown) {
    let xa, xb, top;
    if (opt.within === 'a') { xa = X(p.o, p.i); xb = X(p.o, p.j); top = Math.max(...[p.i, p.j].map(b => cells[p.o][b].n ? Math.max(...cells[p.o][b].vals) : -Infinity)); }
    else { xa = X(p.i, p.o); xb = X(p.j, p.o); }
    const yv = mT - 8 - p.L * 30, lab = S.stars(p.padj);
    s += `<path d="M${xa},${yv + 7} V${yv} H${xb} V${yv + 7}" fill="none" stroke="${opt.within === 'a' ? INK : col[p.o % col.length]}" stroke-width="1.5"/>` + txt((xa + xb) / 2, yv - 4, lab, { b: 'auto', fs: lab === 'ns' ? fs - 3 : fs + 1 });
  }
  // legend
  const lx = W - mR + 22; s += txt(lx, mT + 4, d.nameB, { a: 'start', fs: fs - 2, w: 600 });
  lb.forEach((l, b) => { const yy = mT + 30 + b * 26, k = col[b % col.length]; s += `<rect x="${lx}" y="${yy - 8}" width="16" height="16" fill="${k}" fill-opacity=".25" stroke="${k}" stroke-width="2"/>` + txt(lx + 24, yy, l, { a: 'start', fs: fs - 2 }); });
  return svgWrap(Math.round(W), H, s, opt.ylab);
}

MODES.twoway = {
  name: 'Two-way ANOVA (grouped bars)',
  hint: 'One row per measurement, in three columns: the x-axis factor (e.g. genotype), the colour factor (e.g. treatment), then the value. Paste straight from Excel, Sheets or a CSV.',
  examples: [
    { label: 'Genotype × treatment', set: { ylab: 'Phospho-ERK (fold of WT vehicle)', within: 'a', comp: 'ctrl' }, data: () => EXAMPLES.tw1 },
    { label: 'Diet × sex (no interaction)', set: { ylab: 'Body weight gain (g)', within: 'a', comp: 'ctrl' }, data: () => EXAMPLES.tw2 },
    { label: 'Time × drug, 3 levels', set: { ylab: 'Cell viability (%)', within: 'b', comp: 'ctrl', style: 'dot' }, data: () => EXAMPLES.tw3 }
  ],
  controls: [
    { id: 'within', label: 'Compare', type: 'select', full: true, options: [['a', 'Colours within each x-axis group'], ['b', 'X-axis groups within each colour']] },
    { id: 'comp', label: 'Pairs', type: 'select', options: [['ctrl', 'Each with the first'], ['all', 'All pairs']] },
    { id: 'err', label: 'Error bars', type: 'select', options: [['sem', 'Mean ± SEM'], ['sd', 'Mean ± SD'], ['ci', 'Mean ± 95% CI']] },
    { id: 'style', label: 'Plot', type: 'select', options: [['bar', 'Bars with points'], ['dot', 'Points with mean'], ['box', 'Box with points']] },
    PAL_CTRL,
    { id: 'ylab', label: 'Y-axis label', type: 'text', full: true },
    { id: 'xlab', label: 'X-axis label (optional)', type: 'text', full: true },
    { id: 'inter', label: 'Include the interaction term', type: 'check', full: true },
    { id: 'ns', label: 'Show non-significant brackets (ns)', type: 'check', full: true }
  ],
  defaults: { within: 'a', comp: 'ctrl', err: 'sem', style: 'bar', pal: 'muted', inter: true },
  render(text, o) {
    const d = readLong(text);
    if (!d) return { warn: 'Two-way ANOVA needs three columns: two columns of group names (factors) and one column of numbers.' };
    const { la, lb, rows } = d;
    if (la.length < 2 || lb.length < 2) return { warn: `Each factor needs at least two levels. Found ${la.length} in “${d.nameA}” and ${lb.length} in “${d.nameB}”.` };
    const cells = la.map((_, a) => lb.map((_, b) => { const v = rows.filter(r => r.a === a && r.b === b).map(r => r.v); return v.length ? { ...S.describe(v), vals: v, n: v.length } : { n: 0, vals: [] }; }));
    const empty = cells.flat().filter(c => !c.n).length, ns = cells.flat().map(c => c.n);
    if (empty) return { warn: 'Every combination of the two factors needs at least one value. Some are missing.' };
    const inter = o.inter !== false;
    const fit = twoWay(rows, la.length, lb.length, inter);
    if (!fit || fit.dfE < 1) return { warn: 'There aren’t enough replicates to estimate the error. Each combination needs at least two values.' };
    const pairs = simpleEffects(cells, la, lb, fit, o.comp, o.within);
    const svg = groupedFig(d, cells, pairs, o);
    const term = (name, t) => `<tr><td>${esc(name)}</td><td>${f3(t.ss)}</td><td>${t.df}</td><td>${f3(t.ms)}</td><td>F(${t.df}, ${fit.dfE}) = ${t.F.toFixed(2)}</td><td>${fp(t.p)}</td><td>${S.stars(t.p)}</td></tr>`;
    let html = `<table><caption>Two-way ANOVA (type III sums of squares)</caption><thead><tr><th>Source</th><th>SS</th><th>df</th><th>MS</th><th>F</th><th>p</th><th></th></tr></thead><tbody>${term(d.nameA, fit.A)}${term(d.nameB, fit.B)}${inter ? term(d.nameA + ' × ' + d.nameB, fit.AB) : ''}<tr><td>Residual</td><td>${f3(fit.rss)}</td><td>${fit.dfE}</td><td>${f3(fit.mse)}</td><td></td><td></td><td></td></tr></tbody></table>`;
    html += `<table><caption>Group summary</caption><thead><tr><th>${esc(d.nameA)}</th><th>${esc(d.nameB)}</th><th>n</th><th>Mean</th><th>SD</th><th>SEM</th><th>95% CI</th></tr></thead><tbody>${la.map((a, i) => lb.map((b, j) => { const c = cells[i][j]; return `<tr><td>${esc(a)}</td><td>${esc(b)}</td><td>${c.n}</td><td>${f3(c.mean)}</td><td>${f3(c.sd)}</td><td>${f3(c.sem)}</td><td>${f3(c.mean - c.ci)} to ${f3(c.mean + c.ci)}</td></tr>`; }).join('')).join('')}</tbody></table>`;
    const outerL = o.within === 'a' ? la : lb, innerL = o.within === 'a' ? lb : la;
    html += `<table><caption>Comparisons (pooled-error t-tests, Holm-corrected)</caption><thead><tr><th>Within</th><th>Comparison</th><th>Difference</th><th>95% CI</th><th>t (df)</th><th>p</th><th>Adjusted p</th><th></th></tr></thead><tbody>${pairs.map(p => `<tr><td>${esc(outerL[p.o])}</td><td>${esc(innerL[p.j])} vs ${esc(innerL[p.i])}</td><td>${f3(p.diff)}</td><td>${f3(p.lo)} to ${f3(p.hi)}</td><td>${p.t.toFixed(2)} (${p.df})</td><td>${fp(p.p)}</td><td>${fp(p.padj)}</td><td>${S.stars(p.padj)}</td></tr>`).join('')}</tbody></table>`;
    const bal = ns.every(n => n === ns[0]);
    const nTxt = bal ? `n = ${ns[0]} per group` : `n = ${Math.min(...ns)}–${Math.max(...ns)} per group`;
    const ft = (t, name) => `${name} F(${t.df}, ${fit.dfE}) = ${t.F.toFixed(2)}, ${S.fmtP(t.p)}`;
    let m = `${o.style === 'box' ? 'Boxes show the median and interquartile range with individual values' : `Data are shown as ${ERR_TXT[o.err]} with individual values`} (${nTxt}). `;
    m += `Data were analysed by two-way ANOVA with ${d.nameA.toLowerCase()} and ${d.nameB.toLowerCase()} as factors${inter ? ' and their interaction' : ' (main effects only)'}, using type III sums of squares (${ft(fit.A, 'main effect of ' + d.nameA.toLowerCase() + ':')}; ${ft(fit.B, 'main effect of ' + d.nameB.toLowerCase() + ':')}${inter ? `; ${ft(fit.AB, 'interaction:')}` : ''}). `;
    m += `${o.comp === 'ctrl' ? `Each ${(o.within === 'a' ? d.nameB : d.nameA).toLowerCase()} level was compared with ${esc(innerL[0])}` : `All pairs of ${(o.within === 'a' ? d.nameB : d.nameA).toLowerCase()} levels were compared`} within each ${(o.within === 'a' ? d.nameA : d.nameB).toLowerCase()} using t-tests with the pooled ANOVA error term, and p-values were adjusted with the Holm method.` + (pairs.length ? STAR_KEY : '');
    let warn = '';
    if (!bal) warn = 'Group sizes differ, so type III sums of squares are used. Interpret main effects with care if the interaction is significant.';
    const head = `${d.nameA}: ${S.fmtP(fit.A.p)} · ${d.nameB}: ${S.fmtP(fit.B.p)}${inter ? ` · Interaction: ${S.fmtP(fit.AB.p)}` : ''}`;
    return { svg, warn, head, html, methods: m, fname: o.ylab || 'two-way-anova' };
  }
};
