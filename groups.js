/* Group comparison: figure, statistics, tables and methods text. Used by the
   "Compare groups", "qPCR" and "Western blot" figure types. */

const ERR_TXT = { sem: 'mean ± SEM', sd: 'mean ± SD', ci: 'mean ± 95% confidence interval' };
const errOf = (d, err) => err === 'sd' ? d.sd : err === 'ci' ? d.ci : d.sem;

/* groups: [{name, vals, raw}], desc: describe() per group, pairs: [{i,j,p,padj}] */
function groupFig(groups, desc, pairs, opt) {
  const n = groups.length, col = PALS[opt.pal] || PALS.muted, fs = 17;
  const W = Math.max(360, 140 + n * 120);
  const all = groups.flatMap(g => g.vals);
  const showErr = opt.style !== 'box' && opt.style !== 'violin' && !opt.paired;
  let ymax = Math.max(...all, ...desc.map(d => d.mean + (showErr ? (errOf(d, opt.err) || 0) : 0)), opt.refLine ?? -Infinity);
  let ymin = Math.min(0, ...all);
  if (opt.style !== 'bar' || opt.paired) {
    const lo = Math.min(...all, ...desc.map(d => d.mean - (showErr ? (errOf(d, opt.err) || 0) : 0)), opt.refLine ?? Infinity);
    ymin = lo - (ymax - lo) * .12; if (lo >= 0 && ymin < 0) ymin = 0;
  }
  const shown = pairs.filter(p => opt.ns || (p.padj ?? p.p) < 0.05).sort((a, b) => (a.j - a.i) - (b.j - b.i) || a.i - b.i);
  const levels = [];
  for (const p of shown) { let L = 0; while (levels[L] && levels[L].some(q => !(p.j < q.i || p.i > q.j))) L++; (levels[L] = levels[L] || []).push(p); p.L = L; }
  const nameLines = groups.map(g => wrapWords(g.name, Math.max(8, Math.floor(110 / (fs * .55)))));
  const maxLines = Math.max(...nameLines.map(l => l.length));
  const mL = 86, mR = 18, mT = 24 + levels.length * 34, mB = 26 + maxLines * fs * 1.25, PH = 330, H = mT + PH + mB;
  const { t: ticks, step } = niceTicks(ymin, ymax + (ymax - ymin) * .03); const y0 = ticks[0], y1 = ticks[ticks.length - 1];
  const Y = v => mT + PH - (v - y0) / (y1 - y0) * PH, band = (W - mL - mR) / n, X = i => mL + band * (i + .5), bw = Math.min(78, band * .62);
  let s = `<path d="M${mL},${mT + PH} H${W - mR}" stroke="${INK}" stroke-width="1.6" fill="none"/>` + yAxis(Y, ticks, step, mL, mT, PH, opt.ylab, fs);
  if (y0 < 0 && y1 > 0) s += `<path d="M${mL},${Y(0)} H${W - mR}" stroke="${INK}" stroke-width="1" stroke-dasharray="3 3"/>`;
  if (opt.refLine != null && opt.refLine > y0 && opt.refLine < y1) s += `<path d="M${mL},${Y(opt.refLine)} H${W - mR}" stroke="#777" stroke-width="1.2" stroke-dasharray="5 4"/>`;
  if (opt.paired && n === 2) groups[0].raw.forEach((v, i) => { const w = groups[1].raw[i]; if (v != null && w != null) s += `<path d="M${X(0) + bw * .18},${Y(v)} L${X(1) - bw * .18},${Y(w)}" stroke="#9a9a9a" stroke-width="1.2"/>`; });
  groups.forEach((g, i) => {
    const d = desc[i], c = col[i % col.length], x = X(i), e = errOf(d, opt.err);
    if (opt.style === 'bar' && !opt.paired) { const b0 = Y(Math.max(0, y0)); s += `<rect x="${x - bw / 2}" y="${Math.min(Y(d.mean), b0)}" width="${bw}" height="${Math.abs(b0 - Y(d.mean))}" fill="${c}" fill-opacity=".22" stroke="${c}" stroke-width="2"/>`; }
    if (opt.style === 'box' && !opt.paired) {
      const s2 = [...g.vals].sort((a, b) => a - b), iqr = d.q3 - d.q1, lo = s2.find(v => v >= d.q1 - 1.5 * iqr), hi = [...s2].reverse().find(v => v <= d.q3 + 1.5 * iqr);
      s += `<path d="M${x},${Y(lo)} V${Y(d.q1)} M${x},${Y(d.q3)} V${Y(hi)} M${x - bw * .22},${Y(lo)} H${x + bw * .22} M${x - bw * .22},${Y(hi)} H${x + bw * .22}" stroke="${c}" stroke-width="2"/><rect x="${x - bw / 2}" y="${Y(d.q3)}" width="${bw}" height="${Math.max(0, Y(d.q1) - Y(d.q3))}" fill="${c}" fill-opacity=".22" stroke="${c}" stroke-width="2"/><path d="M${x - bw / 2},${Y(d.median)} H${x + bw / 2}" stroke="${c}" stroke-width="3"/>`;
    }
    if (opt.style === 'violin' && !opt.paired && g.vals.length > 2) {
      const v = g.vals, sd = d.sd, iqr = d.q3 - d.q1, bwk = 0.9 * Math.min(sd, iqr / 1.34 || sd) * v.length ** -0.2 || sd || 1, lo = Math.min(...v), hi = Math.max(...v), K = 60, ds = [];
      for (let q = 0; q <= K; q++) { const t = lo + (hi - lo) * q / K; ds.push([t, v.reduce((a2, x2) => a2 + Math.exp(-0.5 * ((t - x2) / bwk) ** 2), 0)]); }
      const mx = Math.max(...ds.map(q => q[1])), half = Math.min(band * .42, 60);
      s += `<path d="${ds.map((q, k) => `${k ? 'L' : 'M'}${(x + q[1] / mx * half).toFixed(1)},${Y(q[0]).toFixed(1)}`).join('')}${ds.slice().reverse().map(q => `L${(x - q[1] / mx * half).toFixed(1)},${Y(q[0]).toFixed(1)}`).join('')}Z" fill="${c}" fill-opacity=".22" stroke="${c}" stroke-width="1.8"/>`;
      s += `<path d="M${x},${Y(d.q1)} V${Y(d.q3)}" stroke="${INK}" stroke-width="6" stroke-linecap="butt"/><circle cx="${x}" cy="${Y(d.median)}" r="3.6" fill="#fff" stroke="${INK}" stroke-width="1"/>`;
    }
    const r = opt.style === 'violin' ? 3.4 : 5.2, pys = g.vals.map(Y), off = opt.paired ? pys.map(() => 0) : swarm(pys, r);
    const px = opt.paired ? (i === 0 ? x + bw * .18 : x - bw * .18) : x;
    pys.forEach((py, k) => { s += `<circle cx="${(px + (opt.style === 'violin' ? off[k] * .5 : off[k])).toFixed(1)}" cy="${py.toFixed(1)}" r="${r}" fill="${c}" stroke="#fff" stroke-width="1"${opt.style === 'violin' ? ' fill-opacity=".8"' : ''}/>`; });
    if (showErr && isFinite(e)) { const cw = bw * .28; s += `<path d="M${x},${Y(d.mean - e)} V${Y(d.mean + e)} M${x - cw},${Y(d.mean + e)} H${x + cw} ${opt.style === 'bar' ? '' : `M${x - cw},${Y(d.mean - e)} H${x + cw}`}" stroke="${INK}" stroke-width="1.8"/>`; if (opt.style === 'dot') s += `<path d="M${x - bw * .45},${Y(d.mean)} H${x + bw * .45}" stroke="${INK}" stroke-width="2.6"/>`; }
    if (opt.paired) s += `<path d="M${px - bw * .3},${Y(d.mean)} H${px + bw * .3}" stroke="${INK}" stroke-width="2.6"/>`;
    nameLines[i].forEach((l, k) => { s += txt(x, mT + PH + 18 + k * fs * 1.25, l, { b: 'hanging', fs: fs - 1 }); });
  });
  for (const p of shown) {
    const xa = X(p.i) + 4, xb = X(p.j) - 4, lab = S.stars(p.padj ?? p.p), yv = mT - 8 - p.L * 34;
    s += `<path d="M${xa},${yv + 8} V${yv} H${xb} V${yv + 8}" fill="none" stroke="${INK}" stroke-width="1.5"/>` + txt((xa + xb) / 2, yv - 4, lab, { b: 'auto', fs: lab === 'ns' ? fs - 3 : fs + 1 });
  }
  return svgWrap(W, H, s, opt.ylab);
}

const GROUP_TESTS = [
  ['welch', 'Welch’s t-test (2 groups)'],
  ['student', 'Student’s t-test (2 groups)'],
  ['mw', 'Mann–Whitney U test (2 groups, non-parametric)'],
  ['paired', 'Paired t-test (2 matched columns)'],
  ['wil', 'Wilcoxon signed-rank test (2 matched columns, non-parametric)'],
  ['anova', 'One-way ANOVA + Holm-corrected Welch tests (3+ groups)'],
  ['kw', 'Kruskal–Wallis + Dunn’s test (3+ groups, non-parametric)']
];
/* keep the chosen test valid for the number of groups */
function fitTest(test, k) {
  if (k > 2) return ({ welch: 'anova', student: 'anova', paired: 'anova', mw: 'kw', wil: 'kw' })[test] || test;
  return ({ anova: 'welch', kw: 'mw' })[test] || test;
}
function matched(g0, g1) { const a = [], b = []; g0.raw.forEach((v, i) => { const w = g1.raw[i]; if (v != null && w != null) { a.push(v); b.push(w); } }); return [a, b]; }
const median = a => { const s = [...a].sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };

/* returns {pairs, omni, warn, stat}; pairs carry {i,j,stat,df,p,padj,diff} */
function compareStats(groups, test, comp, valsOf = g => g.vals) {
  const out = { pairs: [], omni: null, warn: '', stat: 't' }, k = groups.length;
  if (k < 2) { out.warn = 'Add at least two groups to compare.'; return out; }
  if (groups.some(g => valsOf(g).length < 2)) { out.warn = 'Each group needs at least two values.'; return out; }
  const v = groups.map(valsOf);
  if (test === 'paired' || test === 'wil') {
    const [a, b] = matched(groups[0], groups[1]);
    if (a.length < 2) { out.warn = 'Paired tests need at least two complete rows.'; return out; }
    if (test === 'paired') {
      const d = a.map((x, i) => b[i] - x), ds = S.describe(d), t = ds.mean / ds.sem, df = d.length - 1;
      out.pairs.push({ i: 0, j: 1, stat: t, df, p: S.tTwoSided(Math.abs(t), df), padj: null, diff: ds.mean, npairs: d.length });
    } else {
      const r = S.wilcoxon(a, b); out.stat = 'W';
      out.pairs.push({ i: 0, j: 1, stat: r.W, df: null, p: r.p, padj: null, diff: median(b.map((x, i) => x - a[i])), npairs: a.length, method: r.method });
    }
    return out;
  }
  const prs = []; for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) if (k === 2 || comp === 'all' || i === 0) prs.push([i, j]);
  if (test === 'kw') {
    const kw = S.kruskal(v); out.omni = { name: 'Kruskal–Wallis', txt: `H(${kw.df}) = ${kw.H.toFixed(2)}, ${S.fmtP(kw.p)}`, ...kw }; out.stat = 'z';
    out.pairs = prs.map(([i, j]) => { const r = S.dunn(v, kw, i, j); return { i, j, stat: r.z, df: null, p: r.p, diff: median(v[j]) - median(v[i]) }; });
  } else if (test === 'mw') {
    const r = S.mannWhitney(v[0], v[1]); out.stat = 'U';
    out.pairs = [{ i: 0, j: 1, stat: Math.min(r.U, v[0].length * v[1].length - r.U), df: null, p: r.p, diff: median(v[1]) - median(v[0]), method: r.method }];
  } else if (test === 'anova') {
    const a = S.anova(v); out.omni = { name: 'One-way ANOVA', txt: `F(${a.d1}, ${a.d2}) = ${a.F.toFixed(2)}, ${S.fmtP(a.p)}`, ...a };
    out.pairs = prs.map(([i, j]) => { const r = S.welch(v[j], v[i]); return { i, j, stat: r.t, df: r.df, p: r.p, diff: S.mean(v[j]) - S.mean(v[i]) }; });
  } else {
    const r = (test === 'student' ? S.student : S.welch)(v[1], v[0]);
    out.pairs = [{ i: 0, j: 1, stat: r.t, df: r.df, p: r.p, diff: S.mean(v[1]) - S.mean(v[0]) }];
  }
  const adj = S.holm(out.pairs.map(p => p.p)); out.pairs.forEach((p, q) => { p.padj = out.pairs.length > 1 ? adj[q] : null; });
  return out;
}
const NONPAR = t => t === 'mw' || t === 'wil' || t === 'kw';

function descTable(names, desc, extra) {
  const head = ['Group', 'n', 'Mean', 'SD', 'SEM', '95% CI', 'Median', 'IQR'].concat(extra ? extra.head : []);
  return table(head, desc.map((d, i) => [names[i], d.n, f3(d.mean), f3(d.sd), f3(d.sem), `${f3(d.mean - d.ci)} to ${f3(d.mean + d.ci)}`, f3(d.median), `${f3(d.q1)} to ${f3(d.q3)}`].concat(extra ? extra.rows[i] : [])));
}
function pairTable(names, res, diffLabel) {
  if (!res.pairs.length) return '';
  const adj = res.pairs.some(p => p.padj != null), hasDf = res.pairs.some(p => p.df != null);
  const head = ['Comparison', diffLabel, res.stat].concat(hasDf ? ['df'] : [], ['p'], adj ? ['Adjusted p'] : [], ['']);
  return table(head, res.pairs.map(p => [`${names[p.j]} vs ${names[p.i]}`, f3(p.diff), res.stat === 'U' || res.stat === 'W' ? f3(p.stat) : p.stat.toFixed(2)].concat(hasDf ? [dfTxt(p.df)] : [], [fp(p.p)], adj ? [fp(p.padj)] : [], [S.stars(p.padj ?? p.p)])));
}
/* sentence describing the test, e.g. for the methods paragraph */
function testSentence(names, res, test, comp, what = 'groups') {
  const p0 = res.pairs[0]; if (!p0) return '';
  const a = names[0], b = names[1], vs = comp === 'all' ? `between all pairs of ${what}` : `of each group against ${a}`;
  switch (test) {
    case 'paired': return `${b} was compared with ${a} using a two-tailed paired t-test (t(${p0.df}) = ${p0.stat.toFixed(2)}, ${S.fmtP(p0.p)}).`;
    case 'wil': return `${b} was compared with ${a} using a two-sided Wilcoxon signed-rank test (${p0.method === 'exact' ? 'exact' : 'normal approximation'}; W = ${f3(p0.stat)}, ${S.fmtP(p0.p)}).`;
    case 'mw': return `${b} was compared with ${a} using a two-sided Mann–Whitney U test (${p0.method === 'exact' ? 'exact' : 'normal approximation with continuity correction'}; U = ${f3(p0.stat)}, ${S.fmtP(p0.p)}).`;
    case 'kw': return `Groups were compared using the Kruskal–Wallis test (${res.omni.txt}), followed by Dunn’s test ${vs} with Holm–Bonferroni correction.`;
    case 'anova': return `Groups were compared using one-way ANOVA (${res.omni.txt}), followed by two-tailed Welch’s t-tests ${vs} with Holm–Bonferroni correction.`;
    default: return `${b} was compared with ${a} using a two-tailed ${test === 'student' ? 'Student’s' : 'Welch’s'} t-test (t(${dfTxt(p0.df)}) = ${p0.stat.toFixed(2)}, ${S.fmtP(p0.p)}).`;
  }
}
function plotSentence(desc, opt) {
  const ns = desc.map(d => d.n), nTxt = ns.every(v => v === ns[0]) ? `n = ${ns[0]} per group` : `n = ${ns.join(', ')}`;
  if (opt.paired) return '';
  if (opt.style === 'violin') return `Violins show kernel density estimates (Gaussian kernel, Silverman’s bandwidth) trimmed to the data range, with the median (white dot) and interquartile range (black bar); points show individual values (${nTxt}). `;
  return (opt.style === 'box' ? 'Boxes show the median and interquartile range, whiskers extend to the most extreme values within 1.5 × IQR, and points show individual values' : `Data are shown as ${ERR_TXT[opt.err]} with individual values`) + ` (${nTxt}). `;
}

const GROUP_CTRLS = [
  { id: 'test', label: 'Test', type: 'select', full: true, options: GROUP_TESTS },
  { id: 'comp', label: 'Compare', type: 'select', options: [['ctrl', 'Each group with the first'], ['all', 'All pairs']] },
  { id: 'err', label: 'Error bars', type: 'select', options: [['sem', 'Mean ± SEM'], ['sd', 'Mean ± SD'], ['ci', 'Mean ± 95% CI']] },
  { id: 'style', label: 'Plot', type: 'select', options: [['bar', 'Bars with points'], ['dot', 'Points with mean'], ['box', 'Box with points'], ['violin', 'Violin with points']] },
  PAL_CTRL,
  { id: 'ylab', label: 'Y-axis label', type: 'text', full: true },
  { id: 'ns', label: 'Show non-significant brackets (ns)', type: 'check', full: true }
];

MODES.compare = {
  name: 'Compare groups', group: 'Statistical tests',
  hint: 'One column per group, group names in the first row. Paste straight from Excel, Sheets or a CSV. For paired tests, each row is one subject.',
  examples: [
    { label: 'Two groups', set: { test: 'welch', ylab: 'Tumour volume (mm³)' }, data: 'Vehicle\tDrug X\n412\t268\n455\t301\n389\t245\n498\t322\n431\t279\n467\t236\n402\t294\n444\t257' },
    { label: 'Four groups', set: { test: 'anova', ylab: 'IL-6 mRNA (fold change)' }, data: 'Vehicle\tLPS\tLPS + Drug A 1 µM\tLPS + Drug A 10 µM\n1.00\t6.12\t4.31\t1.88\n0.82\t5.40\t3.62\t2.21\n1.18\t7.35\t4.95\t1.52\n0.91\t6.84\t3.88\t2.47\n1.09\t5.06\t4.60\t1.69\n0.96\t6.63\t3.27\t2.05' },
    { label: 'Paired', set: { test: 'paired', ylab: 'Resting heart rate (bpm)' }, data: 'Before\tAfter 8 weeks\n72\t66\n81\t74\n68\t65\n77\t70\n85\t79\n70\t68\n74\t67\n79\t71\n66\t64\n83\t75' },
    { label: 'Skewed, non-parametric', set: { test: 'kw', style: 'box', ylab: 'Time to wound closure (h)' }, data: 'Control\tGrowth factor\tGrowth factor + inhibitor\n31\t18\t26\n44\t15\t38\n29\t21\t29\n36\t12\t33\n58\t19\t47\n33\t16\t30\n40\t24\t52\n35\t14\t31' }
  ],
  controls: GROUP_CTRLS,
  render(text, o, set) {
    const groups = columns(text).filter(g => g.vals.length);
    if (!groups.length) return { warn: 'Paste some data to begin.' };
    let test = fitTest(o.test, groups.length), warn = '';
    if (test !== o.test) { warn = `${GROUP_TESTS.find(t => t[0] === o.test)[1].split(' (')[0]} needs ${groups.length > 2 ? 'exactly two' : 'three or more'} columns, so ${GROUP_TESTS.find(t => t[0] === test)[1].split(' (')[0]} is used.`; set('test', test); }
    set('comp', o.comp, groups.length < 3);
    const paired = test === 'paired' || test === 'wil';
    const desc = groups.map(g => S.describe(g.vals)), res = compareStats(groups, test, o.comp), names = groups.map(g => g.name);
    const opt = { ...o, paired };
    const svg = groupFig(groups, desc, res.pairs, opt);
    const diffLabel = NONPAR(test) ? 'Median difference' : 'Mean difference';
    let m = plotSentence(desc, opt);
    if (paired && res.pairs[0]) m = `Values from each subject are shown, joined by lines (n = ${res.pairs[0].npairs} pairs); horizontal bars show group means. `;
    m += testSentence(names, res, test, o.comp) + (res.pairs.length ? STAR_KEY : '');
    return { svg, warn: warn || res.warn, head: res.omni ? `${res.omni.name}: ${res.omni.txt}` : res.pairs[0] ? `${GROUP_TESTS.find(t => t[0] === test)[1].split(' (')[0]}: ${S.fmtP(res.pairs[0].p)}` : '', html: descTable(names, desc) + pairTable(names, res, diffLabel), methods: m, fname: o.ylab };
  }
};
