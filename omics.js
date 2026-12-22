/* Omics plots: volcano, MA, clustered heatmap, PCA, enrichment dot plot, Manhattan / QQ. */

const UP = '#c8463d', DOWN = '#3b6fb0', NS = '#c9c9c9';
const DIVERGE = ['#2c5aa0', '#6b93c9', '#b5c9e6', '#f4f4f4', '#f0b9a8', '#d6705a', '#b2302a'];

/* ---------- differential expression table ---------- */
function deTable(text) {
  const { head, rows } = parseTable(text); if (!rows.length) return null;
  const h = head.length ? head : rows[0].map((_, i) => 'Column ' + (i + 1));
  let fc = findCol(h, /^(log2?_?f(old)?_?c(hange)?|log2foldchange|logfc|lfc|log2 fold change|log2fc)$/i);
  if (fc < 0) fc = findCol(h, /fold|fc/i);
  const padj = findCol(h, /(padj|p\.?adj|adj\.?p|fdr|q[ ._-]?val|qvalue|bh)/i);
  let p = findCol(h, /^(p|p[ ._-]?val(ue)?|pvalue|p_val|p\.value|pval)$/i, [padj]); if (p < 0) p = findCol(h, /^p|p.?val/i, [padj, fc]);
  const mean = findCol(h, /(basemean|aveexpr|logcpm|mean|average|expression|intensity)/i, [fc, p, padj]);
  const name = h.findIndex((_, i) => ![fc, p, padj, mean].includes(i) && rows.slice(0, 50).some(r => r[i] && !isNum(r[i])));
  const nums = h.map((_, i) => i).filter(i => rows.slice(0, 50).every(r => r[i] == null || r[i] === '' || isNum(r[i]) || /^na$/i.test(r[i])));
  const pick = (i, k) => i >= 0 ? i : nums.filter(j => ![fc, p, padj, mean, name].includes(j))[k] ?? -1;
  const FC = pick(fc, 0), P = p >= 0 ? p : padj >= 0 ? -1 : pick(-1, fc >= 0 ? 0 : 1);
  const genes = rows.map((r, k) => ({ name: name >= 0 ? r[name] : 'Feature ' + (k + 1), fc: isNum(r[FC]) ? toNum(r[FC]) : NaN, p: P >= 0 && isNum(r[P]) ? toNum(r[P]) : NaN, padj: padj >= 0 && isNum(r[padj]) ? toNum(r[padj]) : NaN, mean: mean >= 0 && isNum(r[mean]) ? toNum(r[mean]) : NaN })).filter(g => isFinite(g.fc) && (isFinite(g.p) || isFinite(g.padj)));
  return { genes, hasP: P >= 0, hasAdj: padj >= 0, hasMean: mean >= 0, meanName: mean >= 0 ? h[mean] : '', fcName: h[FC] };
}
function exampleDE(seed = 3) {
  const r = rng(seed), named = ['IL6', 'CXCL8', 'TNF', 'IL1B', 'CCL2', 'PTGS2', 'NFKBIA', 'SOCS3', 'IRF7', 'ISG15', 'MX1', 'IFIT1', 'IFIT3', 'OAS1', 'CXCL10', 'SAA1', 'MMP9', 'SERPINE1', 'HMOX1', 'ICAM1', 'COL1A1', 'COL3A1', 'FN1', 'ACTA2', 'PPARG', 'FABP4', 'ADIPOQ', 'LEP', 'KLF2', 'KLF4', 'CDH1', 'EPCAM', 'MKI67', 'TOP2A', 'CCNB1', 'CDK1', 'FOS', 'JUN', 'EGR1', 'ATF3'];
  let s = 'gene\tbaseMean\tlog2FoldChange\tpvalue\tpadj\n'; const rows = [];
  for (let i = 0; i < 4000; i++) {
    const de = i < 220, nm = i < named.length ? named[i] : 'GENE' + String(i).padStart(4, '0');
    const fc = de ? (r() < .6 ? 1 : -1) * (1.2 + Math.abs(r.norm()) * 1.6) : r.norm() * .35;
    const bm = Math.exp(3 + r.norm() * 1.8), se = .22 + 1.6 / Math.sqrt(bm), z = fc / se + (de ? 0 : r.norm() * .2), p = Math.max(1e-300, erfc(Math.abs(z) / Math.SQRT2));
    rows.push([nm, bm, fc, p]);
  }
  const q = bh(rows.map(x => x[3]));
  rows.forEach((x, i) => { s += `${x[0]}\t${x[1].toFixed(1)}\t${x[2].toFixed(3)}\t${x[3].toPrecision(3)}\t${q[i].toPrecision(3)}\n`; });
  return s;
}
const DE_CTRLS = [
  { id: 'fc', label: 'Fold-change cut-off', type: 'select', options: [['0.585', '1.5-fold (log2 0.58)'], ['1', '2-fold (log2 1)'], ['2', '4-fold (log2 2)'], ['0', 'None']] },
  { id: 'alpha', label: 'Significance cut-off', type: 'select', options: [['0.05', '0.05'], ['0.01', '0.01'], ['0.1', '0.1'], ['0.001', '0.001']] },
  { id: 'by', label: 'Significance from', type: 'select', options: [['adj', 'Adjusted p (FDR)'], ['p', 'Raw p']] },
  { id: 'nlab', label: 'Label top genes', type: 'select', options: [['10', '10'], ['20', '20'], ['0', 'None'], ['40', '40']] },
  { id: 'genes', label: 'Always label these genes', type: 'text', ph: 'e.g. TP53, MYC', full: true }
];
const DE_DEFAULTS = { fc: '1', alpha: '0.05', by: 'adj', nlab: '10' };
const DE_HINT = 'Paste a differential expression table straight from DESeq2, edgeR, limma or similar: one row per gene, with columns for the gene name, log2 fold change, p-value and adjusted p-value. Columns are found by their names.';
function deClassify(T, o) {
  const fcT = +o.fc, a = +o.alpha; let warn = '';
  let q = T.genes.map(g => g.padj);
  if (o.by === 'adj' && !T.hasAdj) { q = bh(T.genes.map(g => g.p)); warn = 'No adjusted p-value column was found, so p-values were adjusted here (Benjamini–Hochberg). '; }
  T.genes.forEach((g, i) => { g.q = o.by === 'adj' ? q[i] : (isFinite(g.p) ? g.p : g.padj); g.sig = g.q < a && Math.abs(g.fc) >= fcT; g.dir = g.sig ? (g.fc > 0 ? 1 : -1) : 0; g.py = isFinite(g.p) ? g.p : g.padj; });
  const minP = Math.min(...T.genes.map(g => g.py).filter(p => p > 0)); T.genes.forEach(g => { g.ly = -Math.log10(g.py > 0 ? g.py : minP / 10); });
  return warn;
}
function deLabels(T, o, X, Y, bounds) {
  const want = new Set(String(o.genes || '').split(/[,;\s]+/).filter(Boolean).map(s => s.toUpperCase()));
  const top = T.genes.filter(g => g.sig).sort((a, b) => a.py - b.py || Math.abs(b.fc) - Math.abs(a.fc)).slice(0, +o.nlab);
  const list = [...T.genes.filter(g => want.has(String(g.name).toUpperCase())), ...top.filter(g => !want.has(String(g.name).toUpperCase()))];
  return labelSvg(placeLabels(list.map(g => ({ x: X(g), y: Y(g), text: String(g.name), it: true })), bounds, 13), 13);
}
function deCommon(T, o, warn, what) {
  const up = T.genes.filter(g => g.dir > 0).length, dn = T.genes.filter(g => g.dir < 0).length;
  const top = T.genes.filter(g => g.sig).sort((a, b) => a.py - b.py).slice(0, 25);
  const html = table(['Genes', 'Count'], [['Up', up], ['Down', dn], ['Not significant', T.genes.length - up - dn], ['Total', T.genes.length]])
    + (top.length ? table(['Top genes', 'log2 fold change', 'p', 'Adjusted p'], top.map(g => [g.name, g.fc.toFixed(2), g.p ? g.p.toPrecision(3) : '–', isFinite(g.padj) ? g.padj.toPrecision(3) : (o.by === 'adj' ? g.q.toPrecision(3) : '–')])) : '');
  const thr = `${o.by === 'adj' ? 'adjusted p' : 'p'} < ${o.alpha}${+o.fc > 0 ? ` and |log2 fold change| ≥ ${(+o.fc).toFixed(2).replace(/\.?0+$/, '')}` : ''}`;
  const m = `${what} of ${T.genes.length.toLocaleString('en')} genes. Genes with ${thr} are coloured (${up} up, red; ${dn} down, blue)${+o.nlab ? `; the ${Math.min(+o.nlab, up + dn)} most significant are labelled` : ''}.${warn.includes('Benjamini') ? ' P-values were adjusted with the Benjamini–Hochberg procedure.' : ''}`;
  return { html, methods: m, head: `${up} up, ${dn} down` };
}
MODES.volcano = {
  name: 'Volcano plot', hint: DE_HINT,
  examples: [{ label: 'RNA-seq results', set: {}, data: () => exampleDE() }],
  controls: DE_CTRLS, defaults: DE_DEFAULTS,
  render(text, o) {
    const T = deTable(text); if (!T || !T.genes.length) return { warn: 'Paste a table with gene, log2 fold change and p-value columns.' };
    let warn = deClassify(T, o);
    const fs = 17, W = 640, mL = 86, mR = 20, mT = 24, PH = 440, H = mT + PH + 70;
    const xm = Math.max(...T.genes.map(g => Math.abs(g.fc))), xt = niceTicks(-xm, xm), ymx = Math.max(...T.genes.map(g => g.ly)), yt = niceTicks(0, ymx * 1.04);
    const X = v => mL + (v - xt.t[0]) / (xt.t[xt.t.length - 1] - xt.t[0]) * (W - mL - mR), Y = v => mT + PH - v / yt.t[yt.t.length - 1] * PH;
    let s = '';
    const thY = o.by === 'p' ? -Math.log10(+o.alpha) : (() => { const sg = T.genes.filter(g => g.q < +o.alpha); return sg.length ? Math.min(...sg.map(g => g.ly)) : null; })();
    [...T.genes].sort((a, b) => Math.abs(a.dir) - Math.abs(b.dir)).forEach(g => { s += `<circle cx="${X(g.fc).toFixed(1)}" cy="${Y(g.ly).toFixed(1)}" r="${g.sig ? 3.2 : 2.4}" fill="${g.dir > 0 ? UP : g.dir < 0 ? DOWN : NS}"${g.sig ? '' : ' fill-opacity=".7"'}/>`; });
    if (+o.fc > 0) [-1, 1].forEach(sg => { s += `<path d="M${X(sg * +o.fc)},${mT} V${mT + PH}" stroke="#777" stroke-dasharray="4 4"/>`; });
    if (thY != null && thY < yt.t[yt.t.length - 1]) s += `<path d="M${mL},${Y(thY)} H${W - mR}" stroke="#777" stroke-dasharray="4 4"/>`;
    s += deLabels(T, o, g => X(g.fc), g => Y(g.ly), [mL + 4, mT, W - mR, mT + PH - 4]);
    s += yAxis(Y, yt.t, yt.step, mL, mT, PH, '−log10 p-value', fs) + xAxis(X, xt.t, xt.step, mL, mT, PH, W, mR, 'log2 fold change', fs);
    const c = deCommon(T, o, warn, 'Volcano plot');
    return { svg: svgWrap(W, H, s, 'Volcano plot'), warn, head: c.head, html: c.html, methods: c.methods + (o.by === 'adj' ? ' The horizontal line marks the least significant gene passing the adjusted p cut-off.' : ''), fname: 'volcano plot' };
  }
};
MODES.ma = {
  name: 'MA plot', hint: DE_HINT + ' The MA plot also needs a mean expression column (baseMean, AveExpr or logCPM).',
  examples: [{ label: 'RNA-seq results', set: {}, data: () => exampleDE() }],
  controls: DE_CTRLS, defaults: DE_DEFAULTS,
  render(text, o) {
    const T = deTable(text); if (!T || !T.genes.length) return { warn: 'Paste a table with gene, mean expression, log2 fold change and p-value columns.' };
    if (!T.hasMean) return { warn: 'No mean expression column was found (for example baseMean, AveExpr or logCPM).' };
    const warn = deClassify(T, o), logged = /ave|log/i.test(T.meanName), G = T.genes.filter(g => isFinite(g.mean) && (logged || g.mean > 0));
    G.forEach(g => { g.mx = logged ? g.mean : Math.log10(g.mean); });
    const fs = 17, W = 640, mL = 86, mR = 20, mT = 24, PH = 400, H = mT + PH + 70;
    const xt = niceTicks(Math.min(...G.map(g => g.mx)), Math.max(...G.map(g => g.mx))), ym = Math.max(...G.map(g => Math.abs(g.fc))), yt = niceTicks(-ym, ym);
    const X = v => mL + (v - xt.t[0]) / (xt.t[xt.t.length - 1] - xt.t[0]) * (W - mL - mR), Y = v => mT + PH - (v - yt.t[0]) / (yt.t[yt.t.length - 1] - yt.t[0]) * PH;
    let s = `<path d="M${mL},${Y(0)} H${W - mR}" stroke="#555"/>`;
    if (+o.fc > 0) [-1, 1].forEach(sg => { s += `<path d="M${mL},${Y(sg * +o.fc)} H${W - mR}" stroke="#777" stroke-dasharray="4 4"/>`; });
    [...G].sort((a, b) => Math.abs(a.dir) - Math.abs(b.dir)).forEach(g => { s += `<circle cx="${X(g.mx).toFixed(1)}" cy="${Y(g.fc).toFixed(1)}" r="${g.sig ? 3 : 2.2}" fill="${g.dir > 0 ? UP : g.dir < 0 ? DOWN : NS}"${g.sig ? '' : ' fill-opacity=".7"'}/>`; });
    s += deLabels({ genes: G }, o, g => X(g.mx), g => Y(g.fc), [mL + 4, mT, W - mR, mT + PH - 4]);
    s += yAxis(Y, yt.t, yt.step, mL, mT, PH, 'log2 fold change', fs) + xAxis(X, xt.t, xt.step, mL, mT, PH, W, mR, logged ? T.meanName : `log10 ${T.meanName}`, fs);
    const c = deCommon(T, o, warn, 'MA plot');
    return { svg: svgWrap(W, H, s, 'MA plot'), warn, head: c.head, html: c.html, methods: c.methods, fname: 'MA plot' };
  }
};

/* ---------- matrix input (features x samples) ---------- */
function readMatrix(text) {
  const { head, rows } = parseTable(text); if (!rows.length) return null;
  let ann = null, annName = '';
  const data = [];
  for (const r of rows) {
    const vals = r.slice(1);
    if (!ann && vals.length && vals.every(c => c === '' || !isNum(c)) && vals.some(c => c)) { ann = vals; annName = r[0] || 'Group'; continue; }
    if (vals.some(c => isNum(c))) data.push({ name: r[0] || 'Row ' + (data.length + 1), v: vals.map(c => isNum(c) ? toNum(c) : NaN) });
  }
  const k = Math.max(...data.map(d => d.v.length)); const cols = Array.from({ length: k }, (_, j) => head[j + 1] || 'Sample ' + (j + 1));
  data.forEach(d => { while (d.v.length < k) d.v.push(NaN); });
  return { cols, data, ann: ann ? cols.map((_, j) => ann[j] || '') : null, annName };
}
function exampleMatrix(seed = 5) {
  const r = rng(seed), groups = ['Control', 'Control', 'Control', 'Control', 'Treated', 'Treated', 'Treated', 'Treated', 'Knockout', 'Knockout', 'Knockout', 'Knockout'];
  const samples = groups.map((g, i) => `${g[0]}${(i % 4) + 1}`);
  const genes = ['IL6', 'CXCL8', 'TNF', 'IL1B', 'CCL2', 'PTGS2', 'NFKBIA', 'SOCS3', 'ICAM1', 'IRF7', 'ISG15', 'MX1', 'IFIT1', 'OAS1', 'CXCL10', 'COL1A1', 'COL3A1', 'FN1', 'ACTA2', 'TAGLN', 'MKI67', 'TOP2A', 'CCNB1', 'CDK1', 'PCNA', 'GAPDH', 'ACTB', 'B2M', 'RPLP0', 'HPRT1'];
  const eff = g => { const i = genes.indexOf(g); return i < 9 ? [0, 2.5, 1.0] : i < 15 ? [0, 1.8, 2.6] : i < 20 ? [0, -1.6, -0.4] : i < 25 ? [0, 0.3, -2.0] : [0, 0, 0]; };
  let s = 'Gene\t' + samples.join('\t') + '\nGroup\t' + groups.join('\t') + '\n';
  genes.forEach(g => { const e = eff(g), base = 6 + r() * 6; s += g + '\t' + groups.map(gr => (base + e[['Control', 'Treated', 'Knockout'].indexOf(gr)] + r.norm() * .35).toFixed(2)).join('\t') + '\n'; });
  return s;
}

/* ---------- hierarchical clustering ---------- */
function hclust(X, metric, link) {
  const n = X.length; if (n < 2) return { order: [0], tree: { leaf: 0, h: 0 } };
  const dist = (a, b) => {
    if (metric === 'cor') { const ma = S.mean(a), mb = S.mean(b); let sab = 0, saa = 0, sbb = 0; for (let i = 0; i < a.length; i++) { const x = a[i] - ma, y = b[i] - mb; sab += x * y; saa += x * x; sbb += y * y; } return saa && sbb ? 1 - sab / Math.sqrt(saa * sbb) : 1; }
    let s = 0; for (let i = 0; i < a.length; i++) s += (a[i] - b[i]) ** 2; return Math.sqrt(s);
  };
  const D = Array.from({ length: n }, () => new Float64Array(n));
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) D[i][j] = D[j][i] = dist(X[i], X[j]);
  const nodes = X.map((_, i) => ({ leaf: i, h: 0, size: 1 })), active = new Set(nodes.map((_, i) => i)), merges = [];
  while (active.size > 1) {
    let bi = -1, bj = -1, bd = Infinity; const ids = [...active];
    for (let a = 0; a < ids.length; a++) for (let b = a + 1; b < ids.length; b++) { const d = D[ids[a]][ids[b]]; if (d < bd) { bd = d; bi = ids[a]; bj = ids[b]; } }
    const ni = nodes[bi], nj = nodes[bj];
    for (const k of active) if (k !== bi && k !== bj) { const v = link === 'complete' ? Math.max(D[bi][k], D[bj][k]) : link === 'single' ? Math.min(D[bi][k], D[bj][k]) : (D[bi][k] * ni.size + D[bj][k] * nj.size) / (ni.size + nj.size); D[bi][k] = D[k][bi] = v; }
    nodes[bi] = { l: ni, r: nj, h: bd, size: ni.size + nj.size }; active.delete(bj); merges.push(bd);
  }
  const tree = nodes[[...active][0]], order = [];
  (function walk(t) { if (t.leaf != null) order.push(t.leaf); else { walk(t.l); walk(t.r); } })(tree);
  return { order, tree, merges };
}
function dendro(tree, order, horiz, x0, y0, len, span) {
  // horiz: leaves along y (rows); draws from x0 (root side) to x0+len (leaf side)
  const pos = new Map(order.map((k, i) => [k, i])), H = tree.h || 1; let s = '';
  (function walk(t) {
    if (t.leaf != null) return { c: pos.get(t.leaf), h: 0 };
    const a = walk(t.l), b = walk(t.r), c = (a.c + b.c) / 2, d = v => x0 + len * (1 - v / H), q = v => y0 + (v + .5) * span;
    s += horiz ? `<path d="M${d(a.h)},${q(a.c)} H${d(t.h)} V${q(b.c)} H${d(b.h)}" fill="none" stroke="#444" stroke-width="1"/>` : `<path d="M${q(a.c)},${d(a.h)} V${d(t.h)} H${q(b.c)} V${d(b.h)}" fill="none" stroke="#444" stroke-width="1"/>`;
    return { c, h: t.h };
  })(tree);
  return s;
}
MODES.heatmap = {
  name: 'Clustered heatmap',
  hint: 'A matrix with feature names (genes, proteins, metabolites) in the first column and sample names across the first row. An optional row named “Group” with text labels adds a coloured annotation bar.',
  examples: [{ label: 'Expression across 12 samples', set: {}, data: () => exampleMatrix() }],
  controls: [
    { id: 'scale', label: 'Values', type: 'select', options: [['z', 'Z-score each row'], ['none', 'As pasted'], ['log', 'log2(x + 1)']] },
    { id: 'top', label: 'Rows shown', type: 'select', options: [['100', '100 most variable'], ['50', '50 most variable'], ['300', '300 most variable'], ['all', 'All (up to 1,000)']] },
    { id: 'dist', label: 'Distance', type: 'select', options: [['euc', 'Euclidean'], ['cor', '1 − Pearson correlation']] },
    { id: 'link', label: 'Linkage', type: 'select', options: [['average', 'Average'], ['complete', 'Complete'], ['single', 'Single']] },
    { id: 'crow', label: 'Cluster rows', type: 'check' }, { id: 'ccol', label: 'Cluster columns', type: 'check' }
  ],
  defaults: { crow: true, ccol: true },
  render(text, o) {
    const M = readMatrix(text); if (!M || M.data.length < 2 || M.cols.length < 2) return { warn: 'Paste a matrix with at least two rows and two sample columns.' };
    let data = M.data.map(d => ({ name: d.name, v: d.v.map(x => isFinite(x) ? x : 0) })), warn = '';
    if (o.scale === 'log') { if (data.some(d => d.v.some(x => x < 0))) warn = 'Negative values were set to zero before log2. '; data.forEach(d => { d.v = d.v.map(x => Math.log2(Math.max(0, x) + 1)); }); }
    const vr = d => { const m = S.mean(d.v); return d.v.reduce((a, x) => a + (x - m) ** 2, 0); };
    data = data.filter(d => vr(d) > 0 || o.scale !== 'z');
    const lim = o.top === 'all' ? 1000 : +o.top;
    if (data.length > lim) { const n0 = data.length; data = data.sort((a, b) => vr(b) - vr(a)).slice(0, lim); warn += `Showing the ${lim} most variable of ${n0} rows. `; }
    if (o.scale === 'z') data.forEach(d => { const m = S.mean(d.v), sd = Math.sqrt(d.v.reduce((a, x) => a + (x - m) ** 2, 0) / (d.v.length - 1)) || 1; d.z = d.v.map(x => (x - m) / sd); }); else data.forEach(d => { d.z = d.v; });
    const nr = data.length, nc = M.cols.length;
    const R = o.crow ? hclust(data.map(d => d.z), o.dist, o.link) : { order: data.map((_, i) => i) };
    const C = o.ccol ? hclust(M.cols.map((_, j) => data.map(d => d.z[j])), o.dist, o.link) : { order: M.cols.map((_, j) => j) };
    const all = data.flatMap(d => d.z), lo = o.scale === 'z' ? -Math.min(3, Math.max(...all.map(Math.abs))) : Math.min(...all), hi = o.scale === 'z' ? -lo : Math.max(...all);
    const col = v => o.scale === 'z' ? rampColor((v - lo) / (hi - lo), DIVERGE) : rampColor((v - lo) / (hi - lo));
    const fs = 13, cw = Math.max(10, Math.min(36, 560 / nc)), ch = Math.max(2, Math.min(18, 640 / nr)), showRow = ch >= 9;
    const dW = o.crow ? 70 : 0, dH = o.ccol ? 60 : 0, annH = M.ann ? 16 : 0, labW = showRow ? Math.max(...data.map(d => String(d.name).length)) * 7 + 10 : 0;
    const colLab = Math.max(...M.cols.map(c => c.length)) * 6.4 + 10;
    const x0 = 10 + dW, y0 = 14 + dH + (annH ? annH + 6 : 0), PW = cw * nc, PH = ch * nr;
    const groups = M.ann ? [...new Set(M.ann.filter(Boolean))] : [], gcol = Object.fromEntries(groups.map((g, i) => [g, CAT[i % CAT.length]]));
    const W = x0 + PW + labW + 110 + (groups.length ? 120 : 0), H = y0 + PH + colLab + 20;
    let s = '';
    R.order.forEach((ri, i) => C.order.forEach((cj, j) => { s += `<rect x="${(x0 + j * cw).toFixed(1)}" y="${(y0 + i * ch).toFixed(1)}" width="${(cw + .4).toFixed(1)}" height="${(ch + .4).toFixed(1)}" fill="${col(data[ri].z[cj])}"/>`; }));
    if (o.crow && R.tree) s += dendro(R.tree, R.order, true, 10, y0 - ch * 0, dW - 6, ch).replace(/stroke-width="1"/g, 'stroke-width=".9"');
    if (o.ccol && C.tree) s += dendro(C.tree, C.order, false, 10, x0 - cw * 0, dH - 6, cw);
    if (M.ann) C.order.forEach((cj, j) => { s += `<rect x="${x0 + j * cw}" y="${y0 - annH - 4}" width="${cw + .4}" height="${annH}" fill="${gcol[M.ann[cj]] || '#eee'}"/>`; });
    if (showRow) R.order.forEach((ri, i) => { s += txt(x0 + PW + 6, y0 + i * ch + ch / 2, data[ri].name, { a: 'start', fs: Math.min(fs, ch - 1), it: /^[A-Z][A-Z0-9-]{1,9}$/.test(data[ri].name) }); });
    C.order.forEach((cj, j) => { s += `<text transform="translate(${x0 + j * cw + cw / 2},${y0 + PH + 8}) rotate(45)" font-family="${FONT}" font-size="${fs}" fill="${INK}">${esc(M.cols[cj])}</text>`; });
    // legend
    const lx = x0 + PW + labW + 30, ly = y0;
    s += `<defs><linearGradient id="hg" x1="0" y1="1" x2="0" y2="0">${(o.scale === 'z' ? DIVERGE : VIRIDIS).map((c, i, a) => `<stop offset="${i / (a.length - 1)}" stop-color="${c}"/>`).join('')}</linearGradient></defs><rect x="${lx}" y="${ly + 18}" width="14" height="120" fill="url(#hg)" stroke="#999" stroke-width=".5"/>`;
    s += txt(lx, ly + 6, o.scale === 'z' ? 'Z-score' : o.scale === 'log' ? 'log2(x + 1)' : 'Value', { a: 'start', fs: fs, w: 600 }) + txt(lx + 20, ly + 18, f3(hi), { a: 'start', fs: fs - 1 }) + txt(lx + 20, ly + 138, f3(lo), { a: 'start', fs: fs - 1 });
    groups.forEach((g, i) => { const gy = ly + 170 + i * 20; s += `<rect x="${lx}" y="${gy - 6}" width="12" height="12" fill="${gcol[g]}"/>` + txt(lx + 18, gy, g, { a: 'start', fs }); });
    if (groups.length) s += txt(lx, ly + 152, M.annName, { a: 'start', fs, w: 600 });
    const svg = svgWrap(W, H, s, 'Clustered heatmap');
    const html = table(['Matrix', 'Value'], [['Rows shown', nr], ['Samples', nc], ['Row clustering', o.crow ? `${o.link} linkage, ${o.dist === 'cor' ? '1 − Pearson r' : 'Euclidean'}` : 'Off'], ['Column clustering', o.ccol ? `${o.link} linkage, ${o.dist === 'cor' ? '1 − Pearson r' : 'Euclidean'}` : 'Off']])
      + (o.ccol ? table(['Column order', 'Sample'], C.order.map((j, i) => [i + 1, M.cols[j]])) : '');
    const who = o.crow && o.ccol ? 'Rows and columns were' : o.crow ? 'Rows were' : o.ccol ? 'Columns were' : '';
    const m = `Heatmap of ${nr} ${o.top === 'all' ? '' : 'most variable '}features across ${nc} samples${o.scale === 'z' ? '; values are z-scores within each row (colour scale capped at ±3)' : o.scale === 'log' ? '; values are log2(x + 1)' : ''}.${who ? ` ${who} ordered by hierarchical clustering (${o.link} linkage, ${o.dist === 'cor' ? '1 − Pearson correlation' : 'Euclidean'} distance).` : ''}`;
    return { svg, warn, head: '', html, methods: m, fname: 'heatmap' };
  }
};

/* ---------- PCA ---------- */
function ellipse(pts, X, Y) {
  if (pts.length < 3) return '';
  const mx = S.mean(pts.map(p => p[0])), my = S.mean(pts.map(p => p[1])), n = pts.length;
  let a = 0, b = 0, c = 0; pts.forEach(p => { a += (p[0] - mx) ** 2; b += (p[0] - mx) * (p[1] - my); c += (p[1] - my) ** 2; }); a /= n - 1; b /= n - 1; c /= n - 1;
  const e = eigSym([[a, b], [b, c]]), k = Math.sqrt(5.991), out = [];
  for (let i = 0; i <= 60; i++) { const t = i / 60 * 2 * Math.PI, u = Math.cos(t) * k * Math.sqrt(Math.max(0, e.values[0])), v = Math.sin(t) * k * Math.sqrt(Math.max(0, e.values[1])); out.push([mx + u * e.vectors[0][0] + v * e.vectors[1][0], my + u * e.vectors[0][1] + v * e.vectors[1][1]]); }
  return out.map((p, i) => `${i ? 'L' : 'M'}${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join('') + 'Z';
}
function pca(Xs, scale) {
  // Xs: samples x features
  const n = Xs.length, p = Xs[0].length, mu = Array.from({ length: p }, (_, j) => S.mean(Xs.map(r => r[j])));
  let keep = Array.from({ length: p }, (_, j) => j), sd = mu.map((m, j) => Math.sqrt(Xs.reduce((a, r) => a + (r[j] - m) ** 2, 0) / (n - 1)));
  keep = keep.filter(j => sd[j] > 0);
  const Z = Xs.map(r => keep.map(j => (r[j] - mu[j]) / (scale ? sd[j] : 1)));
  const G = Z.map(a => Z.map(b => a.reduce((s, v, k) => s + v * b[k], 0)));
  const e = eigSym(G), tot = e.values.reduce((a, v) => a + Math.max(0, v), 0);
  const ncomp = Math.min(n - 1, keep.length, 10);
  const scores = Z.map((_, i) => e.vectors.slice(0, ncomp).map((v, k) => v[i] * Math.sqrt(Math.max(0, e.values[k]))));
  const load = e.vectors.slice(0, ncomp).map((v, k) => keep.map((_, j) => Z.reduce((a, r, i) => a + r[j] * v[i], 0) / Math.sqrt(Math.max(1e-300, e.values[k]))));
  return { scores, load, keep, varx: e.values.slice(0, ncomp).map(v => Math.max(0, v) / tot), ncomp };
}
MODES.pca = {
  name: 'PCA plot',
  hint: 'A matrix with features (genes, proteins, measurements) in the first column and samples across the first row, as for the heatmap. An optional row named “Group” colours the samples. If your samples are in rows instead, switch the orientation below.',
  examples: [{ label: '12 samples, 3 groups', set: {}, data: () => exampleMatrix() }],
  controls: [
    { id: 'orient', label: 'Samples are in', type: 'select', options: [['cols', 'Columns'], ['rows', 'Rows']] },
    { id: 'pcs', label: 'Components', type: 'select', options: [['12', 'PC1 vs PC2'], ['13', 'PC1 vs PC3'], ['23', 'PC2 vs PC3']] },
    { id: 'pre', label: 'Before PCA', type: 'select', options: [['center', 'Centre only'], ['scale', 'Centre and scale (unit variance)'], ['log', 'log2(x + 1), then centre']] },
    { id: 'ell', label: '95% ellipses per group', type: 'check' }, { id: 'lab', label: 'Label samples', type: 'check' }
  ],
  defaults: { ell: true },
  render(text, o) {
    let samples, X, grp = null;
    if (o.orient === 'rows') {
      const { head, rows } = parseTable(text), gi = head.length ? head.findIndex((h, i) => i > 0 && rows.every(r => !isNum(r[i]))) : -1;
      const num = (head.length ? head : rows[0]).map((_, i) => i).filter(i => i > 0 && i !== gi && rows.some(r => isNum(r[i])));
      samples = rows.map((r, i) => r[0] || 'Sample ' + (i + 1)); X = rows.map(r => num.map(i => isNum(r[i]) ? toNum(r[i]) : 0)); if (gi > 0) grp = rows.map(r => r[gi] || ''); var feats = num.map(i => head[i] || 'Var ' + i);
    } else {
      const M = readMatrix(text); if (!M) return { warn: 'Paste a matrix to begin.' };
      samples = M.cols; X = M.cols.map((_, j) => M.data.map(d => isFinite(d.v[j]) ? d.v[j] : 0)); grp = M.ann; var feats = M.data.map(d => d.name);
    }
    if (!X || X.length < 3 || X[0].length < 2) return { warn: 'PCA needs at least three samples and two features.' };
    if (o.pre === 'log') X = X.map(r => r.map(v => Math.log2(Math.max(0, v) + 1)));
    if (X.length > 400) return { warn: 'This page handles up to 400 samples.' };
    const P = pca(X, o.pre === 'scale'), [a, b] = o.pcs.split('').map(v => +v - 1);
    if (b >= P.ncomp) return { warn: `Only ${P.ncomp} components are available.` };
    const fs = 17, groups = grp ? [...new Set(grp.filter(Boolean))] : [], gcol = Object.fromEntries(groups.map((g, i) => [g, CAT[i % CAT.length]]));
    const legW = groups.length ? Math.min(200, 40 + Math.max(...groups.map(g => g.length)) * 8) : 0, W = 560 + legW, mL = 86, mR = 20 + legW, mT = 24, PH = 420, H = mT + PH + 70;
    const xs = P.scores.map(r => r[a]), ys = P.scores.map(r => r[b]);
    const pad = (v) => { const lo = Math.min(...v), hi = Math.max(...v), d = (hi - lo) * .12 || 1; return [lo - d, hi + d]; };
    let [x0, x1] = pad(xs), [y0, y1] = pad(ys);
    if (o.ell && groups.length) groups.forEach(g => { const pts = P.scores.filter((_, i) => grp[i] === g); if (pts.length >= 3) { /* widen axes to fit ellipses */ const tmp = []; ellipse(pts.map(r => [r[a], r[b]]), v => (tmp.push(['x', v]), 0), v => (tmp.push(['y', v]), 0)); tmp.forEach(([k, v]) => { if (k === 'x') { x0 = Math.min(x0, v); x1 = Math.max(x1, v); } else { y0 = Math.min(y0, v); y1 = Math.max(y1, v); } }); } });
    const xt = niceTicks(x0, x1), yt = niceTicks(y0, y1);
    const X_ = v => mL + (v - xt.t[0]) / (xt.t[xt.t.length - 1] - xt.t[0]) * (W - mL - mR), Y_ = v => mT + PH - (v - yt.t[0]) / (yt.t[yt.t.length - 1] - yt.t[0]) * PH;
    let s = `<path d="M${X_(0)},${mT} V${mT + PH} M${mL},${Y_(0)} H${W - mR}" stroke="#ddd"/>`;
    if (o.ell) groups.forEach(g => { const pts = P.scores.filter((_, i) => grp[i] === g).map(r => [r[a], r[b]]); const d = ellipse(pts, X_, Y_); if (d) s += `<path d="${d}" fill="${gcol[g]}" fill-opacity=".1" stroke="${gcol[g]}" stroke-width="1.4"/>`; });
    P.scores.forEach((r, i) => { s += `<circle cx="${X_(r[a]).toFixed(1)}" cy="${Y_(r[b]).toFixed(1)}" r="6" fill="${grp ? gcol[grp[i]] || '#888' : CAT[0]}" stroke="#fff" stroke-width="1.4"/>`; });
    if (o.lab) s += labelSvg(placeLabels(P.scores.map((r, i) => ({ x: X_(r[a]), y: Y_(r[b]), text: samples[i] })), [mL, mT, W - mR, mT + PH], 13), 13);
    s += yAxis(Y_, yt.t, yt.step, mL, mT, PH, `PC${b + 1} (${(P.varx[b] * 100).toFixed(1)}%)`, fs) + xAxis(X_, xt.t, xt.step, mL, mT, PH, W, mR, `PC${a + 1} (${(P.varx[a] * 100).toFixed(1)}%)`, fs);
    groups.forEach((g, i) => { const ly = mT + 12 + i * 24; s += `<circle cx="${W - legW + 10}" cy="${ly}" r="6" fill="${gcol[g]}"/>` + txt(W - legW + 24, ly, g, { a: 'start', fs: fs - 3 }); });
    const svg = svgWrap(W, H, s, 'PCA plot');
    const tl = k => P.keep.map((j, q) => [feats[j], P.load[k][q]]).sort((u, v) => Math.abs(v[1]) - Math.abs(u[1])).slice(0, 10);
    const html = table(['Component', 'Variance explained', 'Cumulative'], P.varx.map((v, k) => [`PC${k + 1}`, (v * 100).toFixed(1) + '%', (P.varx.slice(0, k + 1).reduce((x, y) => x + y, 0) * 100).toFixed(1) + '%'])) + table([`Top features on PC${a + 1}`, 'Loading', `Top features on PC${b + 1}`, 'Loading'], tl(a).map((r, i) => [r[0], r[1].toFixed(3), tl(b)[i] ? tl(b)[i][0] : '', tl(b)[i] ? tl(b)[i][1].toFixed(3) : '']));
    const m = `Principal component analysis of ${samples.length} samples on ${P.keep.length} features${o.pre === 'scale' ? ', centred and scaled to unit variance' : o.pre === 'log' ? ', log2(x + 1)-transformed and centred' : ', centred'}. PC${a + 1} and PC${b + 1} explain ${(P.varx[a] * 100).toFixed(1)}% and ${(P.varx[b] * 100).toFixed(1)}% of the variance.${o.ell && groups.length ? ' Ellipses are 95% normal-theory regions for each group.' : ''}`;
    return { svg, warn: '', head: `PC${a + 1} ${(P.varx[a] * 100).toFixed(1)}%, PC${b + 1} ${(P.varx[b] * 100).toFixed(1)}%`, html, methods: m, fname: 'PCA' };
  }
};

/* ---------- enrichment dot plot ---------- */
MODES.enrich = {
  name: 'Enrichment dot plot',
  hint: 'An enrichment table from clusterProfiler, g:Profiler, DAVID, Enrichr or GSEA: one row per term, with the term name, gene ratio (such as 12/180) or overlap, gene count and adjusted p-value. Columns are found by their names.',
  examples: [{ label: 'GO biological process', set: {}, data: EXAMPLES.enrich }],
  controls: [
    { id: 'n', label: 'Terms shown', type: 'select', options: [['15', '15'], ['10', '10'], ['20', '20'], ['30', '30']] },
    { id: 'x', label: 'X axis', type: 'select', options: [['ratio', 'Gene ratio'], ['p', '−log10 adjusted p'], ['nes', 'Enrichment score (GSEA)']] }
  ],
  render(text, o) {
    const { head, rows } = parseTable(text); if (!rows.length) return { warn: 'Paste an enrichment table to begin.' };
    const h = head.length ? head : rows[0].map((_, i) => 'Column ' + (i + 1));
    const ti = Math.max(0, findCol(h, /description|term|pathway|name/i)), ri = findCol(h, /generatio|gene ratio|overlap|ratio/i), ci = findCol(h, /^count$|gene.?count|^size$|^k$|genes in|setsize/i), pi = findCol(h, /p\.?adjust|padj|adj|fdr|q.?val/i), ni = findCol(h, /^nes$|enrichment.?score|^es$/i);
    let pr = pi >= 0 ? pi : findCol(h, /p.?val/i);
    const frac = c => { const m = String(c || '').match(/^\s*(\d+)\s*\/\s*(\d+)\s*$/); return m ? [+m[1] / +m[2], +m[1]] : isNum(c) ? [toNum(c), NaN] : [NaN, NaN]; };
    let T = rows.map(r => { const [ratio, k] = ri >= 0 ? frac(r[ri]) : [NaN, NaN]; return { term: r[ti], ratio, count: ci >= 0 && isNum(r[ci]) ? toNum(r[ci]) : k, p: pr >= 0 && isNum(r[pr]) ? toNum(r[pr]) : NaN, nes: ni >= 0 && isNum(r[ni]) ? toNum(r[ni]) : NaN }; }).filter(t => t.term && isFinite(t.p));
    if (!T.length) return { warn: 'No rows with a term and an adjusted p-value were found.' };
    const xk = o.x === 'nes' && T.some(t => isFinite(t.nes)) ? 'nes' : o.x === 'ratio' && T.some(t => isFinite(t.ratio)) ? 'ratio' : 'p';
    let warn = xk !== o.x ? `This table has no ${o.x === 'nes' ? 'enrichment score' : 'gene ratio'} column, so −log10 adjusted p is used. ` : '';
    T = T.sort((a, b) => a.p - b.p).slice(0, +o.n); T.forEach(t => { t.lp = -Math.log10(Math.max(t.p, 1e-300)); t.xv = xk === 'ratio' ? t.ratio : xk === 'nes' ? t.nes : t.lp; });
    T.sort((a, b) => a.xv - b.xv);
    const fs = 15, lines = T.map(t => wrapWords(t.term, 46, 2)), labW = Math.min(360, Math.max(...lines.flat().map(l => l.length)) * 7.4 + 14), rowH = 30;
    const mL = labW + 10, PW = 300, W = mL + PW + 160, mT = 20, PH = T.length * rowH, H = mT + PH + 70;
    const xv = T.map(t => t.xv), xt = niceTicks(Math.min(0, ...xv), Math.max(...xv) * 1.06), X = v => mL + (v - xt.t[0]) / (xt.t[xt.t.length - 1] - xt.t[0]) * PW, Y = i => mT + (T.length - 1 - i) * rowH + rowH / 2;
    const cnts = T.map(t => t.count).filter(isFinite), cmax = Math.max(1, ...cnts), cmin = Math.min(...cnts, cmax), rad = c => isFinite(c) ? 4 + 9 * Math.sqrt((c - cmin + 1) / (cmax - cmin + 1)) : 6;
    const lmin = Math.min(...T.map(t => t.lp)), lmax = Math.max(...T.map(t => t.lp)), colr = l => rampColor(.15 + .8 * (l - lmin) / ((lmax - lmin) || 1), VIRIDIS);
    let s = '';
    T.forEach((t, i) => { s += `<path d="M${mL},${Y(i)} H${mL + PW}" stroke="#eee"/>` + lines[i].map((l, k) => txt(mL - 10, Y(i) + (k - (lines[i].length - 1) / 2) * 15, l, { a: 'end', fs: fs - 1 })).join(''); });
    T.forEach((t, i) => { s += `<circle cx="${X(t.xv).toFixed(1)}" cy="${Y(i)}" r="${rad(t.count).toFixed(1)}" fill="${colr(t.lp)}" stroke="#333" stroke-width=".6"/>`; });
    s += `<path d="M${mL},${mT} V${mT + PH}" stroke="${INK}" stroke-width="1.2"/>` + xAxis(X, xt.t, xt.step, mL, mT, PH, mL + PW, 0, xk === 'ratio' ? 'Gene ratio' : xk === 'nes' ? 'Normalised enrichment score' : '−log10 adjusted p', fs);
    const lx = mL + PW + 30;
    if (cnts.length) { s += txt(lx, mT + 8, 'Genes', { a: 'start', fs, w: 600 }); [cmin, Math.round((cmin + cmax) / 2), cmax].filter((v, i, a) => a.indexOf(v) === i).forEach((c, i) => { const cy = mT + 34 + i * 30; s += `<circle cx="${lx + 12}" cy="${cy}" r="${rad(c)}" fill="#bbb" stroke="#333" stroke-width=".6"/>` + txt(lx + 32, cy, String(c), { a: 'start', fs: fs - 1 }); }); }
    const gy = mT + 140; s += txt(lx, gy, '−log10 adj. p', { a: 'start', fs: fs - 1, w: 600 }) + `<defs><linearGradient id="eg" x1="0" y1="1" x2="0" y2="0">${VIRIDIS.slice(1, 9).map((c, i) => `<stop offset="${i / 7}" stop-color="${c}"/>`).join('')}</linearGradient></defs><rect x="${lx}" y="${gy + 14}" width="14" height="90" fill="url(#eg)"/>` + txt(lx + 20, gy + 14, lmax.toFixed(1), { a: 'start', fs: fs - 2 }) + txt(lx + 20, gy + 104, lmin.toFixed(1), { a: 'start', fs: fs - 2 });
    const svg = svgWrap(W, Math.max(H, gy + 130), s, 'Enrichment dot plot');
    const html = table(['Term', xk === 'ratio' ? 'Gene ratio' : xk === 'nes' ? 'NES' : '−log10 p', 'Genes', 'Adjusted p'], [...T].reverse().map(t => [t.term, f3(t.xv), isFinite(t.count) ? t.count : '–', t.p.toPrecision(3)]));
    const m = `The ${T.length} most significant terms, ranked by ${pi >= 0 ? 'adjusted' : ''} p-value. ${xk === 'ratio' ? 'The x axis is the gene ratio (genes in the term ÷ genes tested); ' : ''}dot size shows the number of genes and colour the −log10 ${pi >= 0 ? 'adjusted ' : ''}p-value.`;
    return { svg, warn: warn + (pi < 0 ? 'No adjusted p-value column was found; raw p-values are used.' : ''), head: '', html, methods: m, fname: 'enrichment' };
  }
};

/* ---------- Manhattan / QQ ---------- */
function exampleGWAS(seed = 9) {
  const r = rng(seed), sizes = [249, 242, 198, 190, 181, 171, 159, 145, 138, 134, 135, 133, 114, 107, 102, 90, 83, 80, 59, 64, 47, 51];
  const peaks = [[2, 61.2, 18, 'rs7581233'], [6, 32.6, 22, 'rs9272346'], [11, 2.2, 9, 'rs2237892'], [16, 53.8, 11, 'rs1421085']];
  let s = 'SNP\tCHR\tBP\tP\n', id = 1000;
  sizes.forEach((mb, ci) => {
    const c = ci + 1, n = Math.round(mb * 32);
    for (let i = 0; i < n; i++) {
      const bp = Math.round(r() * mb * 1e6); let p = r();
      for (const [pc, pm, h, rs] of peaks) if (pc === c && Math.abs(bp / 1e6 - pm) < 0.6) { const d = Math.abs(bp / 1e6 - pm) / 0.6; if (r() < .8) p = Math.pow(10, -(h * (1 - d) ** 2 * (0.5 + r() * .5))) * r(); }
      s += `rs${id++}\t${c}\t${bp}\t${p.toPrecision(3)}\n`;
    }
    for (const [pc, pm, h, rs] of peaks) if (pc === c) s += `${rs}\t${c}\t${Math.round(pm * 1e6)}\t${(Math.pow(10, -h) * 2.3).toPrecision(3)}\n`;
  });
  return s;
}
MODES.manhattan = {
  name: 'Manhattan and QQ plot',
  hint: 'GWAS or QTL summary statistics: one row per variant, with SNP name, chromosome, position and p-value (columns found by names such as SNP, CHR, BP, P). Large files are fine; non-significant points are thinned for drawing only.',
  examples: [{ label: 'GWAS summary statistics', set: {}, data: () => exampleGWAS() }],
  controls: [
    { id: 'view', label: 'View', type: 'select', options: [['man', 'Manhattan plot'], ['qq', 'QQ plot']] },
    { id: 'gw', label: 'Significance line', type: 'select', options: [['5e-8', '5 × 10⁻⁸ (genome-wide)'], ['1e-5', '1 × 10⁻⁵'], ['bonf', 'Bonferroni (0.05 / number of tests)']] },
    { id: 'lab', label: 'Label lead variants', type: 'check' }
  ],
  defaults: { lab: true },
  render(text, o) {
    const { head, rows } = parseTable(text); if (!rows.length) return { warn: 'Paste summary statistics to begin.' };
    const h = head.length ? head : ['SNP', 'CHR', 'BP', 'P'];
    let ci = findCol(h, /^(chr|chrom|chromosome|#chrom|#chr)$/i), bi = findCol(h, /^(bp|pos|position|base_pair_location|ps)$/i), pi = findCol(h, /^(p|pval|p_value|p.value|pvalue|p-value|p_bolt_lmm)$/i), si = findCol(h, /^(snp|rsid|id|variant|marker|variant_id|snpid)$/i);
    if (ci < 0) ci = 1; if (bi < 0) bi = 2; if (pi < 0) pi = 3; if (si < 0) si = 0;
    const chrKey = c => { const t = String(c).replace(/^chr/i, '').toUpperCase(); return t === 'X' ? 23 : t === 'Y' ? 24 : t === 'MT' || t === 'M' ? 25 : +t; };
    const V = rows.map(r => ({ snp: r[si], c: chrKey(r[ci]), bp: toNum(r[bi]), p: toNum(r[pi]) })).filter(v => isFinite(v.c) && isFinite(v.bp) && v.p > 0 && v.p <= 1);
    if (V.length < 10) return { warn: 'No usable rows: check for chromosome, position and p-value columns.' };
    const thr = o.gw === 'bonf' ? 0.05 / V.length : +o.gw, lt = -Math.log10(thr);
    V.forEach(v => { v.l = -Math.log10(v.p); });
    const chi = V.map(v => { const z = qnorm(v.p / 2); return z * z; }).sort((a, b) => a - b), lambda = chi[Math.floor(chi.length / 2)] / 0.4549364231195724;
    const fs = 16; let s = '', W, H;
    const ymax = Math.max(lt + .5, ...V.map(v => v.l)), sig = V.filter(v => v.p < thr);
    // lead variants: most significant per 1 Mb window, greedily
    const leads = []; [...sig].sort((a, b) => a.p - b.p).forEach(v => { if (!leads.some(u => u.c === v.c && Math.abs(u.bp - v.bp) < 1e6)) leads.push(v); });
    if (o.view === 'qq') {
      W = 520; const mL = 76, mT = 20, P = 400; H = mT + P + 70;
      const n = V.length, obs = V.map(v => v.l).sort((a, b) => b - a), exp = obs.map((_, i) => -Math.log10((i + .5) / n)), m = Math.max(obs[0], exp[0]) * 1.05;
      const t = niceTicks(0, m), X = v => mL + v / t.t[t.t.length - 1] * P, Y = v => mT + P - v / t.t[t.t.length - 1] * P;
      s += `<path d="M${X(0)},${Y(0)} L${X(t.t[t.t.length - 1])},${Y(t.t[t.t.length - 1])}" stroke="#c8463d" stroke-width="1.4"/>`;
      const seen = new Set(); obs.forEach((v, i) => { const x = X(exp[i]).toFixed(0), y = Y(v).toFixed(0), k = x + ',' + y; if (seen.has(k)) return; seen.add(k); s += `<circle cx="${x}" cy="${y}" r="2.6" fill="${CAT[0]}"/>`; });
      s += yAxis(Y, t.t, t.step, mL, mT, P, 'Observed −log10 p', fs) + xAxis(X, t.t, t.step, mL, mT, P, mL + P, 0, 'Expected −log10 p', fs) + txt(mL + 14, mT + 12, `λGC = ${lambda.toFixed(3)}`, { a: 'start', fs });
    } else {
      const chrs = [...new Set(V.map(v => v.c))].sort((a, b) => a - b), off = {}, len = {}; let acc = 0;
      chrs.forEach(c => { len[c] = Math.max(...V.filter(v => v.c === c).map(v => v.bp)); });
      const gap = acc => 0; const total = chrs.reduce((a, c) => a + len[c], 0), g = total * .006;
      chrs.forEach(c => { off[c] = acc; acc += len[c] + g; });
      W = 1000; const mL = 76, mR = 16, mT = 30, PH = 340; H = mT + PH + 60;
      const yt = niceTicks(0, ymax * 1.06), X = v => mL + (off[v.c] + v.bp) / acc * (W - mL - mR), Y = l => mT + PH - l / yt.t[yt.t.length - 1] * PH;
      const seen = new Set(), cc = ['#2e5f8f', '#8db3d6'];
      V.forEach(v => { const x = X(v), y = Y(v.l); if (v.l < 2) { const k = (x | 0) + ',' + (y | 0); if (seen.has(k)) return; seen.add(k); } s += `<circle cx="${x.toFixed(1)}" cy="${y.toFixed(1)}" r="${v.p < thr ? 3 : 2.2}" fill="${v.p < thr ? '#c8463d' : cc[chrs.indexOf(v.c) % 2]}"/>`; });
      s += `<path d="M${mL},${Y(lt)} H${W - mR}" stroke="#c8463d" stroke-dasharray="5 4"/>`;
      if (o.gw === '5e-8') s += `<path d="M${mL},${Y(5)} H${W - mR}" stroke="#999" stroke-dasharray="3 4"/>`;
      if (o.lab) s += labelSvg(placeLabels(leads.slice(0, 12).map(v => ({ x: X(v), y: Y(v.l), text: String(v.snp) })), [mL, 0, W - mR, mT + PH], 12), 12);
      s += yAxis(Y, yt.t, yt.step, mL, mT, PH, '−log10 p', fs) + `<path d="M${mL},${mT + PH} H${W - mR}" stroke="${INK}" stroke-width="1.6"/>`;
      chrs.forEach((c, i) => { if (chrs.length > 16 && c > 9 && c < 23 && i % 2) return; s += txt(mL + (off[c] + len[c] / 2) / acc * (W - mL - mR), mT + PH + 16, c === 23 ? 'X' : c === 24 ? 'Y' : c === 25 ? 'MT' : String(c), { fs: fs - 3 }); });
      s += txt(mL + (W - mL - mR) / 2, mT + PH + 42, 'Chromosome', { fs });
    }
    const svg = svgWrap(W, H, s, o.view === 'qq' ? 'QQ plot' : 'Manhattan plot');
    const html = table(['Summary', 'Value'], [['Variants', V.length.toLocaleString('en')], ['Significance threshold', thr.toExponential(2)], ['Variants below threshold', sig.length], ['Independent loci (1 Mb)', leads.length], ['Genomic inflation λGC', lambda.toFixed(3)]])
      + (leads.length ? table(['Lead variant', 'Chromosome', 'Position', 'p'], leads.slice(0, 20).map(v => [v.snp, v.c === 23 ? 'X' : v.c, v.bp.toLocaleString('en'), v.p.toExponential(2)])) : '');
    const m = o.view === 'qq' ? `Quantile–quantile plot of ${V.length.toLocaleString('en')} association p-values against the uniform expectation; genomic inflation factor λGC = ${lambda.toFixed(3)} (median χ² ÷ 0.455).` : `Manhattan plot of ${V.length.toLocaleString('en')} variants. The red dashed line marks p = ${thr.toExponential(1)}${o.gw === '5e-8' ? ' (genome-wide significance) and the grey line p = 1 × 10⁻⁵' : ''}; ${leads.length} independent loci (lead variants at least 1 Mb apart) pass it. λGC = ${lambda.toFixed(3)}.`;
    return { svg, warn: '', head: `${leads.length} loci, λGC ${lambda.toFixed(2)}`, html, methods: m, fname: o.view === 'qq' ? 'QQ plot' : 'Manhattan plot' };
  }
};
