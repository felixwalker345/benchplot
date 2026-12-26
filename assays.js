/* Routine lab assays: qPCR (2^-ΔΔCt), western blot densitometry, ELISA standard
   curve (4PL), dose–response (IC50/EC50), growth curves. */

const unitOf = s => { const m = String(s || '').match(/\(([^)]+)\)\s*$/); return m ? m[1] : ''; };
const stripUnit = s => String(s || '').replace(/\s*\([^)]*\)\s*$/, '').trim();
const SIMPLE_TESTS = [['para', 'Welch’s t-test or one-way ANOVA'], ['nonpar', 'Mann–Whitney or Kruskal–Wallis (non-parametric)']];
const pickTest = (kind, k) => kind === 'nonpar' ? (k > 2 ? 'kw' : 'mw') : (k > 2 ? 'anova' : 'welch');
const assayCtrls = extra => [{ id: 'kind', label: 'Test', type: 'select', full: true, options: SIMPLE_TESTS }, GROUP_CTRLS[1], GROUP_CTRLS[2], GROUP_CTRLS[3], PAL_CTRL].concat(extra, [GROUP_CTRLS[6]]);

/* ---------- qPCR ---------- */
MODES.qpcr = {
  name: 'qPCR fold change (ΔΔCt)', group: 'Lab assays',
  hint: 'Columns: group, target gene Ct, then one or more reference gene Ct columns. One row per biological replicate (average technical replicates first). The first group listed is the control. Enter primer efficiencies under Analysis if they are not close to 100%.',
  examples: [{ label: 'IL6 after LPS', set: { kind: 'para' }, data: EXAMPLES.qpcr }, { label: 'Two reference genes, measured efficiencies', set: { kind: 'para', efft: '94', effr: '98, 101' }, data: EXAMPLES.qpcr2 }],
  controls: assayCtrls([{ id: 'efft', label: 'Target primer efficiency (%)', type: 'text', ph: '100' }, { id: 'effr', label: 'Reference efficiencies (%)', type: 'text', ph: '100, or one per reference gene' }, { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'Relative expression (fold change)', full: true }]),
  render(text, o, set) {
    const { head, order, by } = labelledRows(text);
    if (!order.length) return { warn: 'Paste some data to begin.' };
    const gene = h => stripUnit(h || '').replace(/\s*Ct$/i, '');
    const tg = gene(head[1]) || 'target', nRef = Math.max(1, head.length - 2), refs = [...Array(nRef).keys()].map(j => gene(head[j + 2]) || 'reference ' + (j + 1));
    // efficiencies in %, 100 = perfect doubling; one value for all reference genes or one each
    const pct = (t, n) => { const v = String(t || '').split(/[,;\s]+/).filter(Boolean).map(Number); return [...Array(n).keys()].map(j => v.length ? (v[Math.min(j, v.length - 1)]) : 100); };
    const Et = pct(o.efft, 1)[0], Er = pct(o.effr, nRef);
    if (![Et, ...Er].every(e => e > 50 && e <= 150)) return { warn: 'Primer efficiencies should be percentages between 50 and 150, such as 95.' };
    const lt = Math.log2(1 + Et / 100), lr = Er.map(e => Math.log2(1 + e / 100)), plain = Et === 100 && Er.every(e => e === 100);
    // efficiency-weighted ΔCt in log2 units: target minus the mean of the reference genes (their geometric mean quantity)
    const groups = order.map(name => { const d = by[name].filter(r => r[0] != null && r.slice(1, 1 + nRef).every(v => v != null)).map(r => r[0] * lt - S.mean(r.slice(1, 1 + nRef).map((c, j) => c * lr[j]))); return { name, dct: d }; });
    if (groups.some(g => !g.dct.length)) return { warn: 'Every group needs at least one row with the target and every reference Ct.' };
    const rf = refs.length > 1 ? `the geometric mean of ${refs.slice(0, -1).join(', ')} and ${refs[refs.length - 1]}` : refs[0];
    const base = S.mean(groups[0].dct);
    groups.forEach(g => { g.vals = g.dct.map(d => 2 ** -(d - base)); g.raw = g.vals; });
    set('comp', o.comp, groups.length < 3);
    const test = pickTest(o.kind, groups.length), res = groups.length > 1 ? compareStats(groups, test, o.comp, g => g.dct) : { pairs: [], warn: 'Add a second group to compare.' };
    res.pairs.forEach(p => { p.diff = S.mean(groups[p.j].dct) - S.mean(groups[p.i].dct); });
    const desc = groups.map(g => S.describe(g.vals)), names = order, ylab = o.ylab || `Relative ${tg} expression`;
    const svg = groupFig(groups, desc, res.pairs, { ...o, ylab, refLine: 1, np: NONPAR(test) });
    const html = table(['Group', 'n', 'Mean ΔCt', 'SD ΔCt', 'ΔΔCt', 'Fold change', '95% CI'], groups.map(g => {
      const d = S.describe(g.dct), dd = d.mean - base, h = d.n > 1 ? d.ci : NaN;
      return [g.name, d.n, f3(d.mean), f3(d.sd), f3(dd), f3(2 ** -dd), isFinite(h) ? `${f3(2 ** -(dd + h))} to ${f3(2 ** -(dd - h))}` : '–'];
    })) + pairTable(names, res, 'ΔCt difference');
    const ns = desc.map(d => d.n), nTxt = ns.every(v => v === ns[0]) ? `n = ${ns[0]} per group` : `n = ${ns.join(', ')}`;
    let m = `Relative ${tg} expression was calculated with ${plain ? 'the 2^−ΔΔCt method' : `the efficiency-corrected (Pfaffl) method, using primer efficiencies of ${Et}% for ${tg} and ${Er.map((e, j) => `${e}% for ${refs[j]}`).join(', ')}`}, normalised to ${rf} and expressed relative to the mean of ${names[0]} (${nTxt}). ${o.style === 'box' ? 'Boxes show the median and interquartile range of' : o.style === 'violin' ? 'Violins show the distribution, median and interquartile range of' : `${o.style === 'dot' ? 'Lines' : 'Bars'} show ${ERR_TXT[o.err]} of`} per-replicate fold changes, with individual values. Statistics were performed on ${plain ? 'ΔCt values' : 'efficiency-corrected ΔCt values (log2 units)'}. `;
    m += testSentence(names, res, test, o.comp) + (res.pairs.length ? STAR_KEY : '');
    return { svg, warn: res.warn, head: res.omni ? `${res.omni.name} on ΔCt: ${res.omni.txt}` : '', html, methods: m, fname: `${tg} qPCR` };
  }
};

/* ---------- western blot ---------- */
MODES.wb = {
  name: 'Western blot quantification', group: 'Lab assays',
  hint: 'Three columns: group, target band intensity, loading control intensity (for example from ImageJ or Image Lab). One row per lane. The first group listed is the control.',
  examples: [{ label: 'p-ERK after EGF', set: { kind: 'para' }, data: EXAMPLES.wb }],
  controls: assayCtrls([{ id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'Target / loading control (relative)', full: true }]),
  render(text, o, set) {
    const { head, order, by } = labelledRows(text);
    if (!order.length) return { warn: 'Paste some data to begin.' };
    const tg = stripUnit(head[1] || 'Target'), lc = stripUnit(head[2] || 'loading control');
    const groups = order.map(name => ({ name, ratio: by[name].filter(r => r[0] != null && r[1] > 0).map(r => r[0] / r[1]) }));
    if (groups.some(g => !g.ratio.length)) return { warn: 'Every group needs at least one lane with both intensities (loading control above zero).' };
    const base = S.mean(groups[0].ratio);
    groups.forEach(g => { g.vals = g.ratio.map(v => v / base); g.raw = g.vals; });
    set('comp', o.comp, groups.length < 3);
    const test = pickTest(o.kind, groups.length), res = groups.length > 1 ? compareStats(groups, test, o.comp) : { pairs: [], warn: 'Add a second group to compare.' };
    const desc = groups.map(g => S.describe(g.vals)), names = order, ylab = o.ylab || `${tg} / ${lc} (relative)`;
    const svg = groupFig(groups, desc, res.pairs, { ...o, ylab, refLine: 1, np: NONPAR(test) });
    const m = `Band intensities of ${tg} were normalised to ${lc} in the same lane and expressed relative to the mean of ${names[0]}. ` + plotSentence(desc, { ...o, np: NONPAR(test) }) + testSentence(names, res, test, o.comp) + (res.pairs.length ? STAR_KEY : '');
    return { svg, warn: res.warn, head: res.omni ? `${res.omni.name}: ${res.omni.txt}` : '', html: descTable(names, desc) + pairTable(names, res, NONPAR(test) ? 'Median difference' : 'Mean difference'), methods: m, fname: `${tg} western blot` };
  }
};

/* ---------- 4PL helpers ---------- */
// ELISA form on linear x: y = d + (a - d) / (1 + (x / c)^b), fitted with p = [a, d, log10 c, b]
const f4pl = (x, p) => p[1] + (p[0] - p[1]) / (1 + 10 ** (p[3] * (Math.log10(x) - p[2])));
const inv4pl = (y, p) => { const q = (p[0] - p[1]) / (y - p[1]) - 1; return q > 0 && isFinite(q) ? 10 ** (p[2] + Math.log10(q) / p[3]) : NaN; };
// dose–response (Prism "variable slope") on log10 x: y = bottom + (top - bottom) / (1 + 10^((logEC50 - X) * hill))
const fDR = (X, p) => p[1] + (p[0] - p[1]) / (1 + 10 ** ((p[2] - X) * p[3]));
const meansBy = (xs, ys) => { const m = new Map(); xs.forEach((x, i) => { if (!m.has(x)) m.set(x, []); m.get(x).push(ys[i]); }); return [...m.entries()].sort((a, b) => a[0] - b[0]).map(([x, v]) => ({ x, v, ...S.describe(v) })); };

function logXAxis(X, lo, hi, mL, mT, PH, W, mR, label, fs) {
  const ks = logTicks(lo, hi); let s = `<path d="M${mL},${mT + PH} H${W - mR}" stroke="${INK}" stroke-width="1.6" fill="none"/>`;
  ks.forEach((k, i) => {
    const x = X(k); if (x < mL - 1 || x > W - mR + 1) return;
    s += `<path d="M${x},${mT + PH} V${mT + PH + 7}" stroke="${INK}" stroke-width="1.6"/>` + txt(x, mT + PH + 20, fmtDec(k), { fs: fs - 1 });
    if (i < ks.length - 1) for (let j = 2; j < 10; j++) { const xm = X(k + Math.log10(j)); if (xm > mL && xm < W - mR) s += `<path d="M${xm},${mT + PH} V${mT + PH + 4}" stroke="${INK}" stroke-width="1"/>`; }
  });
  return s + txt(mL + (W - mL - mR) / 2, mT + PH + 50, label, { fs });
}

/* ---------- ELISA ---------- */
MODES.elisa = {
  name: 'ELISA standard curve', group: 'Lab assays',
  hint: 'Columns: sample name, known concentration, absorbance, and an optional dilution factor. Standards have a concentration; samples leave it empty and get read off the curve. Subtract the blank first if you want blank-corrected values.',
  examples: [{ label: 'Cytokine ELISA', set: {}, data: EXAMPLES.elisa }],
  controls: [PAL_CTRL, { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'From the first row', full: true }, { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'From the first row', full: true }],
  render(text, o) {
    const { head, rows } = parseTable(text);
    const std = [], unk = [];
    for (const r of rows) { const y = isNum(r[2]) ? toNum(r[2]) : null; if (y == null) continue; if (isNum(r[1])) std.push({ x: toNum(r[1]), y }); else unk.push({ name: r[0] || 'Sample ' + (unk.length + 1), y, dil: isNum(r[3]) ? toNum(r[3]) : 1 }); }
    const pos = std.filter(s => s.x > 0);
    if (new Set(pos.map(s => s.x)).size < 4) return { warn: 'Add at least four standard concentrations above zero (three columns: name, concentration, absorbance).' };
    const xs = std.map(s => s.x), ys = std.map(s => s.y), lv = meansBy(xs, ys), lp = lv.filter(l => l.x > 0);
    const p0 = [lv[0].mean, lv[lv.length - 1].mean, lp.reduce((s, l) => s + Math.log10(l.x), 0) / lp.length, 1];
    const fit = fitLM(f4pl, xs, ys, p0);
    const p = fit.p, ybar = S.mean(ys), r2 = 1 - fit.rss / ys.reduce((s, y) => s + (y - ybar) ** 2, 0);
    const xl = o.xlab || head[1] || 'Concentration', yl = o.ylab || head[2] || 'Absorbance', u = unitOf(head[1]);
    const lo = lp[0], hi = lp[lp.length - 1], yLo = Math.min(lo.mean, hi.mean), yHi = Math.max(lo.mean, hi.mean), incr = hi.mean > lo.mean;
    unk.forEach(s => {
      s.x = inv4pl(s.y, p);
      if (s.y < yLo || s.y > yHi || !isFinite(s.x)) { const below = (s.y < yLo) === incr; s.flag = below ? 'Below lowest standard' : 'Above top standard'; s.txt = below ? `< ${f3(lo.x * s.dil)}` : `> ${f3(hi.x * s.dil)}`; }
      else s.txt = f3(s.x * s.dil);
    });
    // figure
    const pal = PALS[o.pal] || PALS.muted, c = pal[1], c2 = pal[2], fs = 17, W = 620, mL = 86, mR = 24, mT = 40, PH = 360, mB = 70, H = mT + PH + mB;
    const la = Math.log10(lo.x) - 0.25, lb = Math.log10(hi.x) + 0.25, yt = niceTicks(Math.min(0, ...ys), Math.max(...ys, ...unk.map(s => s.y)) * 1.04);
    const X = l => mL + (l - la) / (lb - la) * (W - mL - mR), Y = v => mT + PH - (v - yt.t[0]) / (yt.t[yt.t.length - 1] - yt.t[0]) * PH;
    let s = '', path = '';
    for (let k = 0; k <= 120; k++) { const l = la + (lb - la) * k / 120, yv = f4pl(10 ** l, p); path += `${k ? 'L' : 'M'}${X(l).toFixed(1)},${Math.max(mT, Math.min(mT + PH, Y(yv))).toFixed(1)}`; }
    s += `<path d="${path}" fill="none" stroke="${c}" stroke-width="2.4"/>`;
    unk.filter(u2 => !u2.flag).forEach(u2 => { const x = X(Math.log10(u2.x)), y = Y(u2.y); s += `<path d="M${x},${y} V${mT + PH}" stroke="${c2}" stroke-width="1" stroke-dasharray="3 3"/><path d="M${x},${y - 7} L${x + 7},${y} L${x},${y + 7} L${x - 7},${y} Z" fill="#fff" stroke="${c2}" stroke-width="2"/>`; });
    pos.forEach(st => { s += `<circle cx="${X(Math.log10(st.x)).toFixed(1)}" cy="${Y(st.y).toFixed(1)}" r="5.2" fill="${c}" stroke="#fff" stroke-width="1.2"/>`; });
    s += yAxis(Y, yt.t, yt.step, mL, mT, PH, yl, fs) + logXAxis(X, 10 ** la, 10 ** lb, mL, mT, PH, W, mR, xl, fs);
    s += `<circle cx="${mL + 18}" cy="${mT + 4}" r="5.2" fill="${c}"/>` + txt(mL + 30, mT + 4, 'Standards', { a: 'start', fs: fs - 3 });
    if (unk.length) s += `<path d="M${mL + 128},${mT - 3} L${mL + 135},${mT + 4} L${mL + 128},${mT + 11} L${mL + 121},${mT + 4} Z" fill="#fff" stroke="${c2}" stroke-width="2"/>` + txt(mL + 143, mT + 4, 'Samples', { a: 'start', fs: fs - 3 });
    const svg = svgWrap(W, H, s, `${yl} standard curve`);
    const html = table(['Parameter', 'Value'], [['Response at zero (A)', f3(p[0])], ['Response at saturation (D)', f3(p[1])], [`Mid-point C${u ? ` (${u})` : ''}`, f3(10 ** p[2])], ['Hill slope (B)', f3(p[3])], ['R²', r2.toFixed(4)], ['Standards', `${std.length} wells, ${lp.length} concentrations above zero`]])
      + (unk.length ? table(['Sample', yl, `Read from curve${u ? ` (${u})` : ''}`, 'Dilution', `Concentration${u ? ` (${u})` : ''}`, ''], unk.map(s2 => [s2.name, f3(s2.y), s2.flag ? '–' : f3(s2.x), s2.dil, s2.txt, s2.flag || ''])) : '');
    const zeros = std.length - pos.length;
    const m = `A four-parameter logistic curve, y = D + (A − D) / (1 + (x/C)^B), was fitted to the standards (${lp.length} concentrations${zeros ? ', including the zero standard' : ''}) by nonlinear least squares (R² = ${r2.toFixed(4)}). Sample concentrations were interpolated from the curve and multiplied by their dilution factor; samples outside the range of the standards are reported as below or above it rather than extrapolated.`;
    const warn = !fit.ok ? 'The curve could not be fitted; check the standards.' : unk.some(s2 => s2.flag) ? 'Some samples fall outside the standard range; dilute and rerun them for an exact value.' : '';
    return { svg, warn, head: `4PL fit, R² = ${r2.toFixed(4)}`, html, methods: m, fname: 'ELISA standard curve' };
  }
};

/* ---------- dose–response ---------- */
function fitDR(lx, y, fixed) {
  const mv = meansBy(lx, y), top = Math.max(...mv.map(m => m.mean)), bot = Math.min(...mv.map(m => m.mean));
  const dec = mv[mv.length - 1].mean < mv[0].mean, half = (top + bot) / 2;
  let le = mv.reduce((b, m) => Math.abs(m.mean - half) < Math.abs(b.mean - half) ? m : b).x;
  const h0 = dec ? -1 : 1, lo = mv[0].x - 3, hi = mv[mv.length - 1].x + 3;
  const clampH = h => Math.max(-10, Math.min(10, h)), clampL = l => Math.max(lo, Math.min(hi, l));
  let r, p;
  if (fixed) { r = fitLM((X, q) => fDR(X, [100, 0, q[0], q[1]]), lx, y, [le, h0], { clamp: q => [clampL(q[0]), clampH(q[1])] }); p = [100, 0, r.p[0], r.p[1]]; r.se = r.cov ? Math.sqrt(r.cov[0][0]) : NaN; }
  else { r = fitLM(fDR, lx, y, [top, bot, le, h0], { clamp: q => [q[0], q[1], clampL(q[2]), clampH(q[3])] }); p = r.p; r.se = r.cov ? Math.sqrt(r.cov[2][2]) : NaN; }
  if (!fixed && p[0] < p[1]) { p = [p[1], p[0], p[2], -p[3]]; } // keep top above bottom
  const yb = S.mean(y); r.r2 = 1 - r.rss / y.reduce((s, v) => s + (v - yb) ** 2, 0); r.p = p; r.mv = mv;
  return r;
}
/* extra sum-of-squares F test: one shared log IC50 (other parameters separate) against separate fits */
function comparePotency(A, B, fixed) {
  const xs = A.lx.map(x => [x, 0]).concat(B.lx.map(x => [x, 1])), ys = A.y.concat(B.y), a = A.fit.p, b = B.fit.p;
  let r;
  if (fixed) r = fitLM((X, q) => fDR(X[0], [100, 0, q[0], X[1] ? q[2] : q[1]]), xs, ys, [(a[2] + b[2]) / 2, a[3], b[3]]);
  else r = fitLM((X, q) => X[1] ? fDR(X[0], [q[3], q[4], q[0], q[5]]) : fDR(X[0], [q[1], q[2], q[0], q[6]]), xs, ys, [(a[2] + b[2]) / 2, a[0], a[1], b[0], b[1], b[3], a[3]]);
  const rssSep = A.fit.rss + B.fit.rss, kSep = fixed ? 4 : 8, d2 = ys.length - kSep;
  if (!r.ok || d2 < 1 || !(rssSep > 0)) return null;
  const F = Math.max(0, (r.rss - rssSep) / 1) / (rssSep / d2);
  return { F, d1: 1, d2, p: S.fUpper(F, 1, d2) };
}
MODES.dose = {
  name: 'Dose–response (IC50 / EC50)', group: 'Lab assays',
  hint: 'First column: concentration. Then one column per compound with its response (for example % viability). Repeat a concentration on several rows for replicates. Zero (vehicle) rows are left off the log axis and the fit.',
  examples: [{ label: 'Cell viability, two drugs', set: { fixed: 'free', show: 'mean' }, data: EXAMPLES.dose }],
  controls: [
    { id: 'fixed', label: 'Curve', type: 'select', options: [['free', 'Fit top and bottom'], ['fix', 'Fix top at 100 and bottom at 0']] },
    { id: 'fitm', label: 'Fit to', type: 'select', options: [['all', 'Every replicate'], ['mean', 'Mean of each concentration']] },
    { id: 'cmp', label: 'Compare potency', type: 'select', options: [['first', 'Each compound with the first'], ['all', 'All pairs'], ['none', 'No comparison']] },
    { id: 'show', label: 'Points', type: 'select', options: [['mean', 'Mean ± SEM'], ['all', 'Every replicate']] },
    PAL_CTRL,
    { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'From the first row', full: true },
    { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'Response', full: true }
  ],
  render(text, o) {
    const cols = columns(text);
    if (cols.length < 2) return { warn: 'Paste a concentration column and at least one response column.' };
    const conc = cols[0], cmp = cols.slice(1).filter(c => c.vals.length), u = unitOf(conc.name);
    const zeros = conc.raw.filter(v => v === 0).length;
    const series = cmp.map(c => { const lx = [], y = []; c.raw.forEach((v, i) => { const x = conc.raw[i]; if (v != null && x > 0) { lx.push(Math.log10(x)); y.push(v); } }); return { name: c.name, lx, y }; });
    if (series.some(sr => new Set(sr.lx).size < 4)) return { warn: 'Each compound needs at least four concentrations above zero.' };
    // fit to every replicate, or to the mean at each concentration when replicate wells are not independent samples
    series.forEach(sr => { sr.allLx = sr.lx; sr.allY = sr.y; if (o.fitm === 'mean') { const mv = meansBy(sr.lx, sr.y); sr.lx = mv.map(m => m.x); sr.y = mv.map(m => m.mean); } });
    series.forEach(sr => { sr.fit = fitDR(sr.lx, sr.y, o.fixed === 'fix'); if (o.fitm === 'mean') sr.fit.mv = meansBy(sr.allLx, sr.allY); });
    const allLx = series.flatMap(sr => sr.allLx), allY = series.flatMap(sr => sr.allY);
    const pal = PALS[o.pal] || PALS.muted, col = k => pal[(k + 1) % pal.length], fs = 17;
    const labW = Math.min(190, 40 + Math.max(...series.map(sr => sr.name.length)) * 8.5);
    const W = 600 + labW, mL = 86, mR = labW, mT = 30, PH = 360, mB = 70, H = mT + PH + mB;
    const la = Math.min(...allLx) - .3, lb = Math.max(...allLx) + .3;
    const yhi = Math.max(...allY, ...series.flatMap(sr => sr.fit.mv.map(m => m.mean + (m.sem || 0)))), ylo = Math.min(0, ...allY);
    const yt = niceTicks(ylo, yhi), y0 = yt.t[0], y1 = yt.t[yt.t.length - 1];
    const X = l => mL + (l - la) / (lb - la) * (W - mL - mR), Y = v => mT + PH - (v - y0) / (y1 - y0) * PH, cy = v => Math.max(mT, Math.min(mT + PH, Y(v)));
    let s = '';
    const ends = [];
    series.forEach((sr, k) => {
      const c = col(k), p = sr.fit.p; let path = '';
      for (let q = 0; q <= 140; q++) { const l = la + (lb - la) * q / 140; path += `${q ? 'L' : 'M'}${X(l).toFixed(1)},${cy(fDR(l, p)).toFixed(1)}`; }
      s += `<path d="${path}" fill="none" stroke="${c}" stroke-width="2.4"/>`;
      if (o.show === 'all') sr.allLx.forEach((l, i) => { s += `<circle cx="${X(l).toFixed(1)}" cy="${Y(sr.allY[i]).toFixed(1)}" r="4.6" fill="${c}" fill-opacity=".85" stroke="#fff" stroke-width="1"/>`; });
      else sr.fit.mv.forEach(m => { const x = X(m.x); if (m.n > 1) s += `<path d="M${x},${Y(m.mean - m.sem)} V${Y(m.mean + m.sem)} M${x - 5},${Y(m.mean - m.sem)} H${x + 5} M${x - 5},${Y(m.mean + m.sem)} H${x + 5}" stroke="${c}" stroke-width="1.6"/>`; s += `<circle cx="${x.toFixed(1)}" cy="${Y(m.mean).toFixed(1)}" r="5.4" fill="${c}" stroke="#fff" stroke-width="1.2"/>`; });
      ends.push({ y: cy(fDR(lb, p)), name: sr.name, c });
    });
    ends.sort((a, b) => a.y - b.y); for (let k = 1; k < ends.length; k++) if (ends[k].y - ends[k - 1].y < 22) ends[k].y = ends[k - 1].y + 22;
    ends.forEach(e => { s += txt(W - mR + 12, e.y, e.name, { a: 'start', fs: fs - 2, fill: e.c, w: 600 }); });
    s += yAxis(Y, yt.t, yt.step, mL, mT, PH, o.ylab || 'Response', fs) + logXAxis(X, 10 ** la, 10 ** lb, mL, mT, PH, W, mR, o.xlab || conc.name, fs);
    const svg = svgWrap(W, H, s, 'Dose–response curves');
    const rows = series.map(sr => {
      const f = sr.fit, p = f.p, dec = p[3] < 0, t = f.df > 0 ? S.tQuantile(0.05, f.df) : NaN, ci = [10 ** (p[2] - t * f.se), 10 ** (p[2] + t * f.se)];
      sr.lab = dec ? 'IC50' : 'EC50'; sr.val = 10 ** p[2]; sr.ci = ci;
      return [sr.name, `${sr.lab} ${f3(sr.val)}${u ? ' ' + u : ''}`, isFinite(ci[0]) ? `${f3(ci[0])} to ${f3(ci[1])}` : '–', f3(p[3]), f3(p[0]), f3(p[1]), f.r2.toFixed(3), sr.y.length];
    });
    let html = table(['Compound', 'Potency', '95% CI', 'Hill slope', 'Top', 'Bottom', 'R²', 'Points'], rows);
    // potency comparison: extra sum-of-squares F test of one shared log IC50/EC50 against separate ones
    const cmpPairs = [];
    if (series.length > 1 && o.cmp !== 'none') for (let i = 0; i < series.length; i++) for (let j = i + 1; j < series.length; j++) if (o.cmp === 'all' || i === 0) cmpPairs.push([i, j]);
    cmpPairs.forEach(pr => { const r = comparePotency(series[pr[0]], series[pr[1]], o.fixed === 'fix'); pr.push(r); });
    const okPairs = cmpPairs.filter(pr => pr[2]), adj = S.holm(okPairs.map(pr => pr[2].p));
    okPairs.forEach((pr, q) => { pr[2].padj = okPairs.length > 1 ? adj[q] : pr[2].p; });
    if (okPairs.length) html += table(['Comparison', 'Potency ratio', 'F', 'df', 'p'].concat(okPairs.length > 1 ? ['Adjusted p'] : [], ['']), okPairs.map(([i, j, r]) => [`${series[j].name} vs ${series[i].name}`, f3(series[j].val / series[i].val), r.F.toFixed(2), `${r.d1}, ${r.d2}`, fp(r.p)].concat(okPairs.length > 1 ? [fp(r.padj)] : [], [S.stars(r.padj)])));
    const reps = series[0].fit.mv.map(m => m.n), nTxt0 = reps.every(v => v === reps[0]) ? `n = ${reps[0]} replicates per concentration` : 'replicates per concentration as listed', nTxt = nTxt0 + (o.fitm === 'mean' ? '; curves were fitted to the mean at each concentration' : '');
    let m = `Responses were fitted with a four-parameter logistic (variable slope) model against log10 concentration by nonlinear least squares${o.fixed === 'fix' ? ', with top and bottom fixed at 100 and 0' : ''}. ${o.show === 'all' ? 'Points show individual replicates' : 'Points show mean ± SEM'} (${nTxt}). ` + series.map(sr => `${sr.name}: ${sr.lab} = ${f3(sr.val)}${u ? ' ' + u : ''} (95% CI ${f3(sr.ci[0])} to ${f3(sr.ci[1])})`).join('; ') + '. Confidence intervals come from the asymptotic standard error of log ' + series[0].lab + '.';
    if (okPairs.length) m += ` Potencies were compared with an extra sum-of-squares F test of a shared log ${series[0].lab} against separate values${okPairs.length > 1 ? ', with Holm–Bonferroni correction' : ''} (` + okPairs.map(([i, j, r]) => `${series[j].name} vs ${series[i].name}: F(${r.d1}, ${r.d2}) = ${r.F.toFixed(2)}, ${S.fmtP(r.padj)}`).join('; ') + ').';
    const warn = (zeros ? `${zeros} row${zeros > 1 ? 's' : ''} at zero concentration ${zeros > 1 ? 'were' : 'was'} left out of the fit. ` : '') + series.filter(sr => sr.val < 10 ** Math.min(...sr.lx) || sr.val > 10 ** Math.max(...sr.lx)).map(sr => `${sr.name}'s ${sr.lab} lies outside the tested range, so treat it as an estimate.`).join(' ');
    return { svg, warn, head: series.map(sr => `${sr.name} ${sr.lab} = ${f3(sr.val)}${u ? ' ' + u : ''}`).join(' · '), html, methods: m, fname: 'dose-response' };
  }
};

/* ---------- growth curves ---------- */
function growthStats(t, y, w) {
  let mu = -Infinity, at = NaN;
  for (let i = 0; i + w <= t.length; i++) {
    const tt = t.slice(i, i + w), yy = y.slice(i, i + w); if (yy.some(v => !(v > 0))) continue;
    const r = S.pearson(tt, yy.map(Math.log)); if (r.slope > mu) { mu = r.slope; at = (tt[0] + tt[w - 1]) / 2; }
  }
  let auc = 0; for (let i = 1; i < t.length; i++) auc += (t[i] - t[i - 1]) * (y[i] + y[i - 1]) / 2;
  return { mu, td: mu > 0 ? Math.LN2 / mu : NaN, max: Math.max(...y), auc, at };
}
MODES.growth = {
  name: 'Growth curves', group: 'Lab assays',
  hint: 'First column: time. Then one column per well or culture (OD600, cell counts or fluorescence). Give replicate columns the same name and they are averaged.',
  examples: [{ label: 'Bacterial growth, two strains', set: { scale: 'lin', band: 'sd', win: '5' }, data: EXAMPLES.growth }],
  controls: [
    { id: 'scale', label: 'Y axis', type: 'select', options: [['lin', 'Linear'], ['log', 'Logarithmic']] },
    { id: 'band', label: 'Shaded band', type: 'select', options: [['sd', 'Mean ± SD'], ['sem', 'Mean ± SEM'], ['none', 'Mean only']] },
    { id: 'win', label: 'Growth-rate window', type: 'select', options: [['3', '3 time points'], ['4', '4 time points'], ['5', '5 time points'], ['6', '6 time points']] },
    PAL_CTRL,
    { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'From the first row', full: true },
    { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'OD600', full: true }
  ],
  render(text, o) {
    const { head, rows } = parseTable(text);
    const data = rows.filter(r => isNum(r[0])).map(r => r.map(c => isNum(c) ? toNum(c) : null));
    if (data.length < 4 || (head.length || data[0].length) < 2) return { warn: 'Paste a time column and at least one culture column, with at least four time points.' };
    const k = Math.max(...data.map(r => r.length)), t = data.map(r => r[0]);
    const conds = [], by = {};
    for (let j = 1; j < k; j++) { const nm = (head[j] || 'Culture ' + j).trim(); if (!by[nm]) { by[nm] = { name: nm, reps: [] }; conds.push(by[nm]); } by[nm].reps.push(data.map(r => r[j] ?? null)); }
    const w = Math.min(+o.win || 5, t.length);
    conds.forEach(c => {
      c.mean = t.map((_, i) => { const v = c.reps.map(r => r[i]).filter(x => x != null); return v.length ? S.mean(v) : null; });
      c.err = t.map((_, i) => { const v = c.reps.map(r => r[i]).filter(x => x != null); if (v.length < 2) return 0; const d = S.describe(v); return o.band === 'sem' ? d.sem : o.band === 'sd' ? d.sd : 0; });
      c.st = c.reps.map(r => { const tt = [], yy = []; r.forEach((v, i) => { if (v != null) { tt.push(t[i]); yy.push(v); } }); return growthStats(tt, yy, Math.min(w, tt.length)); });
      c.vals = c.st.map(s2 => s2.mu).filter(isFinite); c.raw = c.vals;
    });
    const pal = PALS[o.pal] || PALS.muted, col = q => pal[(q + 1) % pal.length], fs = 17, log = o.scale === 'log';
    const labW = Math.min(190, 30 + Math.max(...conds.map(c => c.name.length)) * 8.5);
    const W = 600 + labW, mL = 86, mR = labW, mT = 30, PH = 360, mB = 70, H = mT + PH + mB;
    const xt = niceTicks(Math.min(...t), Math.max(...t)), xa = xt.t[0], xb = xt.t[xt.t.length - 1];
    const hiV = Math.max(...conds.flatMap(c => c.mean.map((m, i) => m == null ? -Infinity : m + c.err[i])));
    const loPos = Math.min(...conds.flatMap(c => c.mean.map((m, i) => m != null && m - c.err[i] > 0 ? m - c.err[i] : m > 0 ? m : Infinity)));
    let Y, yax;
    if (log) {
      const a = Math.log10(loPos) - .05, b = Math.log10(hiV) + .05, ks = logTicks(10 ** a, 10 ** b), ticks = [];
      ks.forEach(q => [1, 2, 5].forEach(mm => { const v = Math.log10(mm) + q; if (v >= a - 1e-9 && v <= b + 1e-9 && (b - a < 2.2 || mm === 1)) ticks.push(v); }));
      Y = v => mT + PH - (Math.log10(Math.max(v, 10 ** a)) - a) / (b - a) * PH;
      yax = yAxis(l => mT + PH - (l - a) / (b - a) * PH, ticks, 1, mL, mT, PH, o.ylab || 'OD600', fs, l => { const v = 10 ** l; return v >= 1 ? String(+v.toPrecision(3)) : String(+v.toPrecision(2)); });
    } else {
      const yt = niceTicks(Math.min(0, ...conds.flatMap(c => c.mean.filter(m => m != null))), hiV), y0 = yt.t[0], y1 = yt.t[yt.t.length - 1];
      Y = v => mT + PH - (v - y0) / (y1 - y0) * PH; yax = yAxis(Y, yt.t, yt.step, mL, mT, PH, o.ylab || 'OD600', fs);
    }
    const X = v => mL + (v - xa) / (xb - xa) * (W - mL - mR);
    let s = ''; const ends = [];
    conds.forEach((c, q) => {
      const cc = col(q), idx = t.map((_, i) => i).filter(i => c.mean[i] != null);
      if (o.band !== 'none') s += `<path d="${idx.map((i, z) => `${z ? 'L' : 'M'}${X(t[i]).toFixed(1)},${Y(c.mean[i] + c.err[i]).toFixed(1)}`).join('')}${idx.slice().reverse().map(i => `L${X(t[i]).toFixed(1)},${Y(c.mean[i] - c.err[i]).toFixed(1)}`).join('')}Z" fill="${cc}" fill-opacity=".18"/>`;
      s += `<path d="${idx.map((i, z) => `${z ? 'L' : 'M'}${X(t[i]).toFixed(1)},${Y(c.mean[i]).toFixed(1)}`).join('')}" fill="none" stroke="${cc}" stroke-width="2.4" stroke-linejoin="round"/>`;
      const li = idx[idx.length - 1]; ends.push({ y: Y(c.mean[li]), name: c.name, c: cc });
    });
    ends.sort((a, b) => a.y - b.y); for (let z = 1; z < ends.length; z++) if (ends[z].y - ends[z - 1].y < 22) ends[z].y = ends[z - 1].y + 22;
    ends.forEach(e => { s += txt(W - mR + 12, e.y, e.name, { a: 'start', fs: fs - 2, fill: e.c, w: 600 }); });
    s += yax + xAxis(X, xt.t, xt.step, mL, mT, PH, W, mR, o.xlab || head[0] || 'Time', fs);
    const svg = svgWrap(W, H, s, 'Growth curves');
    const tu = unitOf(head[0]) || 'time unit', ms = v => v.length ? S.describe(v) : null;
    const fmtMS = v => { const d = ms(v.filter(isFinite)); return !d ? '–' : d.n > 1 ? `${f3(d.mean)} ± ${f3(d.sd)}` : f3(d.mean); };
    let res = { pairs: [] }, test = conds.length > 2 ? 'anova' : 'welch', warn = '';
    if (conds.length > 1 && conds.every(c => c.vals.length >= 2)) res = compareStats(conds, test, 'ctrl');
    else if (conds.length > 1) warn = 'Growth rates are compared only when each condition has at least two replicate columns.';
    const html = table(['Condition', 'Replicates', `µmax (per ${tu})`, `Doubling time (${tu === 'time unit' ? 'time units' : tu})`, 'Max value', 'Area under curve'], conds.map(c => [c.name, c.reps.length, fmtMS(c.st.map(s2 => s2.mu)), fmtMS(c.st.map(s2 => s2.td)), fmtMS(c.st.map(s2 => s2.max)), fmtMS(c.st.map(s2 => s2.auc))]))
      + (res.pairs.length ? pairTable(conds.map(c => c.name), res, 'µmax difference') : '');
    const reps = conds.map(c => c.reps.length), nTxt = reps.every(v => v === reps[0]) ? `n = ${reps[0]} replicate cultures per condition` : `n = ${reps.join(', ')} replicate cultures`;
    let m = `Lines show the mean${o.band === 'none' ? '' : ` and shaded bands the ${o.band === 'sem' ? 'SEM' : 'SD'}`} (${nTxt}). For each culture, the maximum specific growth rate (µmax) was taken as the steepest least-squares slope of ln(${o.ylab || 'OD'}) against time over ${w} consecutive time points; doubling time = ln 2 / µmax. Values in the table are mean ± SD.`;
    if (res.pairs.length) m += ' µmax ' + testSentence(conds.map(c => c.name), res, test, 'ctrl', 'conditions').replace(/^Groups were compared/, 'was compared between conditions').replace(/^(\S.*?) was compared with/, 'of $1 was compared with that of') + STAR_KEY;
    return { svg, warn, head: res.omni ? `µmax, ${res.omni.name}: ${res.omni.txt}` : '', html, methods: m, fname: 'growth curves' };
  }
};

/* ---------- Michaelis–Menten enzyme kinetics ---------- */
const fMM = (x, p) => p[0] * x / (p[1] + x);
MODES.mm = {
  name: 'Enzyme kinetics (Michaelis–Menten)',
  hint: 'First column: substrate concentration. Then one column of initial rates per condition (for example without and with an inhibitor). Repeat a concentration on several rows for replicates.',
  examples: [{ label: 'With and without inhibitor', set: { view: 'mm' }, data: EXAMPLES.mm }],
  controls: [
    { id: 'view', label: 'View', type: 'select', options: [['mm', 'Michaelis–Menten curve'], ['lb', 'Lineweaver–Burk (double reciprocal)']] },
    { id: 'show', label: 'Points', type: 'select', options: [['mean', 'Mean ± SEM'], ['all', 'Every replicate']] },
    { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'From the first row', full: true },
    { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'Initial rate (v)', full: true }
  ],
  render(text, o) {
    const cols = columns(text); if (cols.length < 2) return { warn: 'Paste a substrate column and at least one rate column.' };
    const sub = cols[0], su = unitOf(sub.name), series = cols.slice(1).filter(c => c.vals.length).map(c => { const x = [], y = []; c.raw.forEach((v, i) => { const s0 = sub.raw[i]; if (v != null && s0 > 0) { x.push(s0); y.push(v); } }); return { name: c.name, x, y, vu: unitOf(c.name) }; });
    if (series.some(sr => new Set(sr.x).size < 3)) return { warn: 'Each condition needs at least three substrate concentrations above zero.' };
    series.forEach(sr => {
      sr.mv = meansBy(sr.x, sr.y); const vmax0 = Math.max(...sr.mv.map(m => m.mean)) * 1.15, half = sr.mv.reduce((b, m) => Math.abs(m.mean - vmax0 / 2) < Math.abs(b.mean - vmax0 / 2) ? m : b).x;
      sr.fit = fitLM(fMM, sr.x, sr.y, [vmax0, half], { clamp: q => [q[0], Math.max(q[1], 1e-12)] });
      const f = sr.fit, ym = S.mean(sr.y); f.r2 = 1 - f.rss / sr.y.reduce((a, v) => a + (v - ym) ** 2, 0); f.t = f.df > 0 ? S.tQuantile(0.05, f.df) : NaN; f.se = f.cov ? [Math.sqrt(f.cov[0][0]), Math.sqrt(f.cov[1][1])] : [NaN, NaN];
    });
    const fs = 17, col = k => CAT[k % CAT.length], labW = Math.min(190, 40 + Math.max(...series.map(sr => sr.name.length)) * 8.5);
    const W = 600 + labW, mL = 86, mR = labW, mT = 30, PH = 360, mB = 70, H = mT + PH + mB, lb = o.view === 'lb';
    const pts = sr => o.show === 'all' ? sr.x.map((x, i) => ({ x, y: sr.y[i], e: 0 })) : sr.mv.map(m => ({ x: m.x, y: m.mean, e: m.n > 1 ? m.sem : 0 }));
    let s = '', X, Y, xt, yt;
    if (!lb) {
      const xm = Math.max(...series.flatMap(sr => sr.x)), ym = Math.max(...series.flatMap(sr => [...sr.y, sr.fit.p[0]]));
      xt = niceTicks(0, xm); yt = niceTicks(0, ym * 1.05);
      X = v => mL + v / xt.t[xt.t.length - 1] * (W - mL - mR); Y = v => mT + PH - v / yt.t[yt.t.length - 1] * PH;
      series.forEach((sr, k) => { const c = col(k), p = sr.fit.p; let d = ''; for (let q = 0; q <= 120; q++) { const x = xt.t[xt.t.length - 1] * q / 120; d += `${q ? 'L' : 'M'}${X(x).toFixed(1)},${Y(fMM(x, p)).toFixed(1)}`; } s += `<path d="${d}" fill="none" stroke="${c}" stroke-width="2.4"/><path d="M${mL},${Y(p[0])} H${W - mR}" stroke="${c}" stroke-dasharray="3 4" stroke-opacity=".7"/>`; });
    } else {
      const ix = series.flatMap(sr => sr.x.map(v => 1 / v)), iy = series.flatMap(sr => sr.y.filter(v => v > 0).map(v => 1 / v)), xl0 = Math.min(...series.map(sr => -1 / sr.fit.p[1])) * 1.15;
      xt = niceTicks(Math.min(xl0, 0), Math.max(...ix)); yt = niceTicks(0, Math.max(...iy) * 1.05);
      X = v => mL + (v - xt.t[0]) / (xt.t[xt.t.length - 1] - xt.t[0]) * (W - mL - mR); Y = v => mT + PH - (v - yt.t[0]) / (yt.t[yt.t.length - 1] - yt.t[0]) * PH;
      s += `<path d="M${X(0)},${mT} V${mT + PH}" stroke="#999"/>`;
      series.forEach((sr, k) => { const p = sr.fit.p, a = -1 / p[1], b = xt.t[xt.t.length - 1], f = v => p[1] / p[0] * v + 1 / p[0]; s += `<path d="M${X(a)},${Y(f(a))} L${X(b)},${Y(f(b))}" stroke="${col(k)}" stroke-width="2.4"/>`; });
    }
    const ends = [];
    series.forEach((sr, k) => {
      const c = col(k);
      pts(sr).forEach(q => { const xx = lb ? 1 / q.x : q.x, yy = lb ? 1 / q.y : q.y; if (!isFinite(yy) || yy < 0) return; const px = X(xx), py = Y(yy); if (q.e && !lb) s += `<path d="M${px},${Y(q.y - q.e)} V${Y(q.y + q.e)} M${px - 5},${Y(q.y - q.e)} H${px + 5} M${px - 5},${Y(q.y + q.e)} H${px + 5}" stroke="${c}" stroke-width="1.6"/>`; s += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="5.2" fill="${c}" stroke="#fff" stroke-width="1.2"/>`; });
      const p = sr.fit.p; ends.push({ y: lb ? Y(p[1] / p[0] * xt.t[xt.t.length - 1] + 1 / p[0]) : Y(fMM(xt.t[xt.t.length - 1], p)), name: sr.name, c });
    });
    ends.sort((a, b) => a.y - b.y); for (let z = 1; z < ends.length; z++) if (ends[z].y - ends[z - 1].y < 22) ends[z].y = ends[z - 1].y + 22;
    ends.forEach(e => { s += txt(W - mR + 12, e.y, e.name, { a: 'start', fs: fs - 2, fill: e.c, w: 600 }); });
    const xlab = o.xlab || sub.name || 'Substrate', ylab = o.ylab || 'Initial rate (v)';
    s += yAxis(Y, yt.t, yt.step, mL, mT, PH, lb ? `1 / ${ylab}` : ylab, fs) + xAxis(X, xt.t, xt.step, mL, mT, PH, W, mR, lb ? `1 / ${xlab}` : xlab, fs);
    const svg = svgWrap(W, H, s, 'Enzyme kinetics');
    const ci = (f, j) => `${f3(f.p[j] - f.t * f.se[j])} to ${f3(f.p[j] + f.t * f.se[j])}`;
    const html = table(['Condition', 'Vmax', '95% CI', `Km${su ? ` (${su})` : ''}`, '95% CI', 'R²', 'Points'], series.map(sr => [sr.name, `${f3(sr.fit.p[0])} ± ${f3(sr.fit.se[0])}`, ci(sr.fit, 0), `${f3(sr.fit.p[1])} ± ${f3(sr.fit.se[1])}`, ci(sr.fit, 1), sr.fit.r2.toFixed(3), sr.y.length]));
    const m = `Initial rates were fitted to the Michaelis–Menten equation, v = Vmax·[S] / (Km + [S]), by nonlinear least squares (values ± SE). ${series.map(sr => `${sr.name}: Vmax = ${f3(sr.fit.p[0])}, Km = ${f3(sr.fit.p[1])}${su ? ' ' + su : ''}`).join('; ')}.${lb ? ' The double-reciprocal plot shows the data with lines drawn from the nonlinear fits, not from a linear regression of the reciprocals.' : ' Dashed lines mark Vmax.'}`;
    return { svg, warn: '', head: series.map(sr => `${sr.name} Km ${f3(sr.fit.p[1])}`).join(' · '), html, methods: m, fname: 'enzyme kinetics' };
  }
};
