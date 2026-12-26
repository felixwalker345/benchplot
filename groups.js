/* Group comparison: figure, statistics, tables and methods text. Used by the
   "Compare groups", "qPCR" and "Western blot" figure types. */

const ERR_TXT = { sem: 'mean ± SEM', sd: 'mean ± SD', ci: 'mean ± 95% confidence interval' };
const errOf = (d, err) => err === 'sd' ? d.sd : err === 'ci' ? d.ci : d.sem;

/* groups: [{name, vals, raw}], desc: describe() per group, pairs: [{i,j,p,padj}] */
function groupFig(groups, desc, pairs, opt) {
  const n = groups.length, col = PALS[opt.pal] || PALS.muted, fs = 17;
  const W = Math.max(360, 140 + n * 120);
  const all = groups.flatMap(g => g.vals);
  if (opt.np && opt.style === 'bar') opt = { ...opt, style: 'dot' }; // bars of medians are not used
  const showErr = opt.style !== 'box' && opt.style !== 'violin' && !opt.paired;
  // centre and error bar: mean ± SEM/SD/CI, or median with IQR for non-parametric tests
  const cen = d => opt.np ? d.median : d.mean, eLo = d => opt.np ? d.q1 : d.mean - (errOf(d, opt.err) || 0), eHi = d => opt.np ? d.q3 : d.mean + (errOf(d, opt.err) || 0);
  let ymax = Math.max(...all, ...desc.map(d => showErr ? eHi(d) : d.mean), opt.refLine ?? -Infinity);
  let ymin = Math.min(0, ...all);
  if (opt.style !== 'bar' || opt.paired) {
    const lo = Math.min(...all, ...desc.map(d => showErr ? eLo(d) : d.mean), opt.refLine ?? Infinity);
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
    if (showErr && isFinite(eLo(d)) && isFinite(eHi(d))) { const cw = bw * .28, lo = eLo(d), hi = eHi(d); s += `<path d="M${x},${Y(lo)} V${Y(hi)} M${x - cw},${Y(hi)} H${x + cw} ${opt.style === 'bar' ? '' : `M${x - cw},${Y(lo)} H${x + cw}`}" stroke="${INK}" stroke-width="1.8"/>`; if (opt.style === 'dot') s += `<path d="M${x - bw * .45},${Y(cen(d))} H${x + bw * .45}" stroke="${INK}" stroke-width="2.6"/>`; }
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
  ['anova', 'One-way ANOVA + Tukey (all pairs) or Dunnett (vs first group) (3+ groups)'],
  ['wanova', 'Welch’s ANOVA + Games–Howell (3+ groups, unequal variances)'],
  ['kw', 'Kruskal–Wallis + Dunn’s test (3+ groups, non-parametric)']
];
/* keep the chosen test valid for the number of groups */
function fitTest(test, k) {
  if (k > 2) return ({ welch: 'anova', student: 'anova', paired: 'anova', mw: 'kw', wil: 'kw' })[test] || test;
  return ({ anova: 'welch', wanova: 'welch', kw: 'mw' })[test] || test;
}
function matched(g0, g1) { const a = [], b = []; g0.raw.forEach((v, i) => { const w = g1.raw[i]; if (v != null && w != null) { a.push(v); b.push(w); } }); return [a, b]; }
const median = a => { const s = [...a].sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };

/* returns {pairs, omni, warn, stat, post, es}; pairs carry {i,j,stat,df,p,padj,diff,ci,es} */
const ssWithin = v => v.reduce((s, g) => { const m = S.mean(g); return s + g.reduce((t, x) => t + (x - m) ** 2, 0); }, 0);
function compareStats(groups, test, comp, valsOf = g => g.vals) {
  const out = { pairs: [], omni: null, warn: '', stat: 't', post: '', es: '' }, k = groups.length;
  if (k < 2) { out.warn = 'Add at least two groups to compare.'; return out; }
  if (groups.some(g => valsOf(g).length < 2)) { out.warn = 'Each group needs at least two values.'; return out; }
  const v = groups.map(valsOf);
  if (test === 'paired' || test === 'wil') {
    const [a, b] = matched(groups[0], groups[1]);
    if (a.length < 2) { out.warn = 'Paired tests need at least two complete rows.'; return out; }
    if (test === 'paired') {
      const d = a.map((x, i) => b[i] - x), ds = S.describe(d), t = ds.mean / ds.sem, df = d.length - 1, tc = S.tQuantile(0.05, df);
      out.es = 'Cohen’s dz';
      out.pairs.push({ i: 0, j: 1, stat: t, df, p: S.tTwoSided(Math.abs(t), df), padj: null, diff: ds.mean, ci: [ds.mean - tc * ds.sem, ds.mean + tc * ds.sem], es: ds.mean / ds.sd, npairs: d.length });
    } else {
      const r = S.wilcoxon(a, b); out.stat = 'W'; out.es = 'r (rank-biserial)';
      // matched-pairs rank-biserial correlation, positive when the second column is higher
      const d = b.map((x, i) => x - a[i]).filter(x => x !== 0), rk = S.ranks(d.map(Math.abs)).r, pos = rk.reduce((s2, q, i) => s2 + (d[i] > 0 ? q : 0), 0), tot = rk.reduce((s2, q) => s2 + q, 0);
      out.pairs.push({ i: 0, j: 1, stat: r.W, df: null, p: r.p, padj: null, diff: median(b.map((x, i) => x - a[i])), npairs: a.length, method: r.method, es: tot ? (2 * pos - tot) / tot : 0 });
    }
    return out;
  }
  const prs = []; for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) if (k === 2 || comp === 'all' || i === 0) prs.push([i, j]);
  const N = v.flat().length, ms = v.map(S.mean), ns = v.map(g => g.length);
  if (test === 'kw') {
    const kw = S.kruskal(v); out.omni = { name: 'Kruskal–Wallis', txt: `H(${kw.df}) = ${kw.H.toFixed(2)}, ${S.fmtP(kw.p)}, ε² = ${(kw.H / (N - 1)).toFixed(2)}`, ...kw }; out.stat = 'z'; out.post = 'dunn';
    out.pairs = prs.map(([i, j]) => { const r = S.dunn(v, kw, i, j); return { i, j, stat: r.z, df: null, p: r.p, diff: median(v[j]) - median(v[i]) }; });
  } else if (test === 'mw') {
    const r = S.mannWhitney(v[0], v[1]); out.stat = 'U'; out.es = 'r (rank-biserial)';
    out.pairs = [{ i: 0, j: 1, stat: Math.min(r.U, v[0].length * v[1].length - r.U), df: null, p: r.p, diff: median(v[1]) - median(v[0]), method: r.method, hl: S.hodgesLehmann(v[0], v[1]), es: 1 - 2 * r.U / (v[0].length * v[1].length) }];
  } else if (test === 'anova') {
    const a = S.anova(v), dfE = N - k, mse = ssWithin(v) / dfE, gm = S.mean(v.flat()), sst = v.flat().reduce((t, x) => t + (x - gm) ** 2, 0);
    out.omni = { name: 'One-way ANOVA', txt: `F(${a.d1}, ${a.d2}) = ${a.F.toFixed(2)}, ${S.fmtP(a.p)}, η² = ${(1 - mse * dfE / sst).toFixed(2)}`, ...a };
    if (comp === 'all') {
      out.post = 'tukey'; out.stat = 'q'; const qc = S.qtukey(0.95, k, dfE);
      out.pairs = prs.map(([i, j]) => { const se = Math.sqrt(mse / 2 * (1 / ns[i] + 1 / ns[j])), diff = ms[j] - ms[i]; return { i, j, stat: Math.abs(diff) / se, df: dfE, p: 1 - S.ptukey(Math.abs(diff) / se, k, dfE), diff, ci: [diff - qc * se, diff + qc * se] }; });
    } else {
      out.post = 'dunnett'; const lam = ns.slice(1).map(n => Math.sqrt(n / (n + ns[0]))), tc = S.dunnettCrit(lam, dfE);
      out.pairs = prs.map(([i, j]) => { const se = Math.sqrt(mse * (1 / ns[j] + 1 / ns[0])), diff = ms[j] - ms[0], t = diff / se; return { i, j, stat: t, df: dfE, p: S.dunnettP(t, lam, dfE), diff, ci: [diff - tc * se, diff + tc * se] }; });
    }
  } else if (test === 'wanova') {
    const a = S.welchAnova(v), va = v.map(g => S.describe(g).sd ** 2);
    out.omni = { name: 'Welch’s ANOVA', txt: `F(${a.d1}, ${a.d2.toFixed(1)}) = ${a.F.toFixed(2)}, ${S.fmtP(a.p)}`, ...a }; out.post = 'gh'; out.stat = 'q';
    out.pairs = prs.map(([i, j]) => {
      const u = va[i] / ns[i], w = va[j] / ns[j], se = Math.sqrt((u + w) / 2), df = (u + w) ** 2 / (u * u / (ns[i] - 1) + w * w / (ns[j] - 1)), diff = ms[j] - ms[i], qc = S.qtukey(0.95, k, df);
      return { i, j, stat: Math.abs(diff) / se, df, p: 1 - S.ptukey(Math.abs(diff) / se, k, df), diff, ci: [diff - qc * se, diff + qc * se] };
    });
  } else {
    const r = (test === 'student' ? S.student : S.welch)(v[1], v[0]), d = S.describe(v[0]), e = S.describe(v[1]), n1 = d.n, n2 = e.n;
    const sp = Math.sqrt(((n1 - 1) * d.sd ** 2 + (n2 - 1) * e.sd ** 2) / (n1 + n2 - 2)), se = test === 'student' ? sp * Math.sqrt(1 / n1 + 1 / n2) : Math.sqrt(d.sd ** 2 / n1 + e.sd ** 2 / n2);
    const diff = e.mean - d.mean, tc = S.tQuantile(0.05, r.df); out.es = 'Hedges’ g';
    out.pairs = [{ i: 0, j: 1, stat: r.t, df: r.df, p: r.p, diff, ci: [diff - tc * se, diff + tc * se], es: diff / sp * (1 - 3 / (4 * (n1 + n2) - 9)) }];
  }
  // Tukey, Dunnett and Games–Howell p values are already adjusted; Dunn's test gets Holm
  if (out.post === 'dunn') { const adj = S.holm(out.pairs.map(p => p.p)); out.pairs.forEach((p, q) => { p.padj = out.pairs.length > 1 ? adj[q] : null; }); }
  else out.pairs.forEach(p => { p.padj = null; });
  return out;
}
const NONPAR = t => t === 'mw' || t === 'wil' || t === 'kw';

function descTable(names, desc, extra) {
  const head = ['Group', 'n', 'Mean', 'SD', 'SEM', '95% CI', 'Median', 'IQR'].concat(extra ? extra.head : []);
  return table(head, desc.map((d, i) => [names[i], d.n, f3(d.mean), f3(d.sd), f3(d.sem), `${f3(d.mean - d.ci)} to ${f3(d.mean + d.ci)}`, f3(d.median), `${f3(d.q1)} to ${f3(d.q3)}`].concat(extra ? extra.rows[i] : [])));
}
function pairTable(names, res, diffLabel) {
  if (!res.pairs.length) return '';
  const adj = res.pairs.some(p => p.padj != null), hasDf = res.pairs.some(p => p.df != null), hasCi = res.pairs.some(p => p.ci), hasEs = res.pairs.some(p => p.es != null), multi = ['tukey', 'dunnett', 'gh'].includes(res.post);
  const ciHead = multi ? '95% CI (adjusted)' : '95% CI';
  const head = ['Comparison', diffLabel].concat(hasCi ? [ciHead] : [], [res.stat], hasDf ? ['df'] : [], [multi ? 'Adjusted p' : 'p'], adj ? ['Adjusted p'] : [], hasEs ? [res.es] : [], ['']);
  return table(head, res.pairs.map(p => [`${names[p.j]} vs ${names[p.i]}`, f3(p.diff)].concat(hasCi ? [p.ci ? `${f3(p.ci[0])} to ${f3(p.ci[1])}` : '–'] : [], [res.stat === 'U' || res.stat === 'W' ? f3(p.stat) : p.stat.toFixed(2)], hasDf ? [p.df != null ? dfTxt(p.df) : '–'] : [], [fp(p.p)], adj ? [fp(p.padj)] : [], hasEs ? [p.es != null ? p.es.toFixed(2) : '–'] : [], [S.stars(p.padj ?? p.p)])));
}
/* sentence describing the test, e.g. for the methods paragraph */
function testSentence(names, res, test, comp, what = 'groups') {
  const p0 = res.pairs[0]; if (!p0) return '';
  const a = names[0], b = names[1], vs = comp === 'all' ? `between all pairs of ${what}` : `of each group against ${a}`;
  switch (test) {
    case 'paired': return `${b} was compared with ${a} using a two-tailed paired t-test (t(${p0.df}) = ${p0.stat.toFixed(2)}, ${S.fmtP(p0.p)}; mean difference ${f3(p0.diff)}, 95% CI ${f3(p0.ci[0])} to ${f3(p0.ci[1])}; Cohen’s dz = ${p0.es.toFixed(2)}).`;
    case 'wil': return `${b} was compared with ${a} using a two-sided Wilcoxon signed-rank test (${p0.method === 'exact' ? 'exact' : 'normal approximation'}; W = ${f3(p0.stat)}, ${S.fmtP(p0.p)}; matched-pairs rank-biserial r = ${p0.es.toFixed(2)}).`;
    case 'mw': return `${b} was compared with ${a} using a two-sided Mann–Whitney U test (${p0.method === 'exact' ? 'exact' : 'normal approximation with continuity correction'}; U = ${f3(p0.stat)}, ${S.fmtP(p0.p)}; Hodges–Lehmann shift ${f3(p0.hl)}; rank-biserial r = ${p0.es.toFixed(2)}).`;
    case 'kw': return `Groups were compared using the Kruskal–Wallis test (${res.omni.txt}), followed by Dunn’s test ${vs} with Holm–Bonferroni correction.`;
    case 'anova': return `Groups were compared using one-way ANOVA (${res.omni.txt}), followed by ${res.post === 'tukey' ? `Tukey’s test ${vs}` : `Dunnett’s test ${vs}`}; differences are given with ${res.post === 'tukey' ? 'Tukey' : 'Dunnett'}-adjusted 95% confidence intervals.`;
    case 'wanova': return `Groups were compared using Welch’s ANOVA, which does not assume equal variances (${res.omni.txt}), followed by the Games–Howell test ${vs}${comp === 'all' ? '' : ' (adjusted for all pairwise comparisons)'}.`;
    default: return `${b} was compared with ${a} using a two-tailed ${test === 'student' ? 'Student’s' : 'Welch’s'} t-test (t(${dfTxt(p0.df)}) = ${p0.stat.toFixed(2)}, ${S.fmtP(p0.p)}; mean difference ${f3(p0.diff)}, 95% CI ${f3(p0.ci[0])} to ${f3(p0.ci[1])}; Hedges’ g = ${p0.es.toFixed(2)}).`;
  }
}
function plotSentence(desc, opt) {
  const ns = desc.map(d => d.n), nTxt = ns.every(v => v === ns[0]) ? `n = ${ns[0]} per group` : `n = ${ns.join(', ')}`;
  if (opt.paired) return '';
  if (opt.np && opt.style !== 'box' && opt.style !== 'violin') return `Data are shown as median with interquartile range and individual values (${nTxt}). `;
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
const REP_CTRL = { id: 'rep', label: 'Replicates', type: 'select', full: true, options: [['none', 'Each value is a separate sample'], ['avg', 'First column is a sample ID: average rows with the same ID']] };

/* technical replicates: average values that share a sample ID (first column) within each group */
function averageReplicates(text) {
  const { head, rows } = parseTable(text), ids = rows.map(r => String(r[0] ?? '').trim()), order = [...new Set(ids.filter(Boolean))];
  const groups = head.slice(1).map((h, j) => {
    const by = new Map(); rows.forEach((r, i) => { const c = r[j + 1]; if (ids[i] && isNum(c)) { if (!by.has(ids[i])) by.set(ids[i], []); by.get(ids[i]).push(toNum(c)); } });
    const raw = order.map(id => by.has(id) ? S.mean(by.get(id)) : null);
    return { name: h || 'Column ' + (j + 2), raw, vals: raw.filter(x => x != null), nrows: [...by.values()].reduce((a, b) => a + b.length, 0) };
  });
  return { groups, nSamples: order.length, nRows: rows.length };
}
/* first column of text labels that repeat: probably sample IDs with technical replicates */
function looksReplicated(text) {
  const { rows } = parseTable(text), c = rows.map(r => String(r[0] ?? '').trim()).filter(Boolean);
  return c.length > 2 && !c.some(isNum) && new Set(c).size < c.length ? c.find((x, i) => c.indexOf(x) !== i) : '';
}
/* Shapiro–Wilk per group: a hint when a parametric test meets clearly skewed data */
function normalityNote(groups, test) {
  if (NONPAR(test)) return { note: '', col: groups.map(() => '–') };
  const sw = groups.map(g => g.vals.length >= 3 ? S.shapiro(g.vals) : null);
  const bad = groups.filter((g, i) => sw[i] && sw[i].p < 0.05);
  const note = bad.length ? `${bad.map(g => g.name).join(', ')} ${bad.length === 1 ? 'does' : 'do'} not look normally distributed (Shapiro–Wilk p < 0.05). If the data are skewed, consider the non-parametric test under Analysis. With few values per group this check can miss problems, so also look at the points.` : '';
  return { note, col: sw.map(r => r ? fp(r.p) : '–') };
}

MODES.compare = {
  name: 'Compare groups', group: 'Statistical tests',
  hint: 'One column per group, group names in the first row. Paste straight from Excel, Sheets or a CSV. For paired tests, each row is one subject.',
  examples: [
    { label: 'Two groups', set: { test: 'welch', ylab: 'Tumour volume (mm³)' }, data: 'Vehicle\tDrug X\n412\t268\n455\t301\n389\t245\n498\t322\n431\t279\n467\t236\n402\t294\n444\t257' },
    { label: 'Four groups', set: { test: 'anova', ylab: 'IL-6 mRNA (fold change)' }, data: 'Vehicle\tLPS\tLPS + Drug A 1 µM\tLPS + Drug A 10 µM\n1.00\t6.12\t4.31\t1.88\n0.82\t5.40\t3.62\t2.21\n1.18\t7.35\t4.95\t1.52\n0.91\t6.84\t3.88\t2.47\n1.09\t5.06\t4.60\t1.69\n0.96\t6.63\t3.27\t2.05' },
    { label: 'Paired', set: { test: 'paired', ylab: 'Resting heart rate (bpm)' }, data: 'Before\tAfter 8 weeks\n72\t66\n81\t74\n68\t65\n77\t70\n85\t79\n70\t68\n74\t67\n79\t71\n66\t64\n83\t75' },
    { label: 'Skewed, non-parametric', set: { test: 'kw', style: 'box', ylab: 'Time to wound closure (h)' }, data: 'Control\tGrowth factor\tGrowth factor + inhibitor\n31\t18\t26\n44\t15\t38\n29\t21\t29\n36\t12\t33\n58\t19\t47\n33\t16\t30\n40\t24\t52\n35\t14\t31' }
  ],
  controls: GROUP_CTRLS.slice(0, 1).concat([REP_CTRL], GROUP_CTRLS.slice(1)),
  render(text, o, set) {
    let groups, repTxt = '', repWarn = '';
    if (o.rep === 'avg') {
      const A = averageReplicates(text); groups = A.groups.filter(g => g.vals.length);
      if (A.nSamples) repTxt = `Technical replicates were averaged within each sample before analysis (${A.nRows} rows from ${A.nSamples} samples), so n counts samples. `;
    } else {
      groups = columns(text).filter(g => g.vals.length);
      const rep = looksReplicated(text); if (rep) repWarn = `The first column repeats labels such as “${rep}”. If these are samples measured more than once, choose “average rows with the same ID” under Analysis, so each sample counts once.`;
    }
    if (!groups.length) return { warn: 'Paste some data to begin.' };
    let test = fitTest(o.test, groups.length), warn = '';
    if (test !== o.test) { warn = `${GROUP_TESTS.find(t => t[0] === o.test)[1].split(' (')[0]} needs ${groups.length > 2 ? 'exactly two' : 'three or more'} columns, so ${GROUP_TESTS.find(t => t[0] === test)[1].split(' (')[0]} is used.`; set('test', test); }
    set('comp', o.comp, groups.length < 3);
    const np = NONPAR(test); set('err', o.err, np);
    const paired = test === 'paired' || test === 'wil';
    const desc = groups.map(g => S.describe(g.vals)), res = compareStats(groups, test, o.comp), names = groups.map(g => g.name);
    const opt = { ...o, paired, np };
    const svg = groupFig(groups, desc, res.pairs, opt), norm = normalityNote(groups, test);
    const diffLabel = NONPAR(test) ? 'Median difference' : 'Mean difference';
    let m = plotSentence(desc, opt);
    if (paired && res.pairs[0]) m = `Values from each subject are shown, joined by lines (n = ${res.pairs[0].npairs} pairs); horizontal bars show group means. `;
    m = repTxt + m + testSentence(names, res, test, o.comp) + (res.pairs.length ? STAR_KEY : '');
    return { svg, warn: [warn || res.warn, repWarn, norm.note].filter(Boolean).join(' '), head: res.omni ? `${res.omni.name}: ${res.omni.txt}` : res.pairs[0] ? `${GROUP_TESTS.find(t => t[0] === test)[1].split(' (')[0]}: ${S.fmtP(res.pairs[0].p)}` : '', html: descTable(names, desc, NONPAR(test) ? null : { head: ['Shapiro–Wilk p'], rows: norm.col.map(c => [c]) }) + pairTable(names, res, diffLabel), methods: m, fname: o.ylab };
  }
};
