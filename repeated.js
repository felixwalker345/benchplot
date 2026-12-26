/* Repeated measures: the same subjects measured at several time points or under several conditions.
   One-way repeated-measures ANOVA with Greenhouse–Geisser correction, or the Friedman test;
   follow-up paired tests with Holm correction. */
MODES.rm = {
  name: 'Repeated measures', group: 'Statistical tests',
  about: 'Compare the same subjects measured at several time points or under several conditions, with repeated-measures ANOVA or the Friedman test.',
  words: 'repeated measures rm anova within subject time course longitudinal friedman greenhouse geisser sphericity paired follow-up timepoints',
  hint: 'One row per subject and one column per time point or condition, names in the first row. A first column of subject IDs is optional. Subjects with a missing value are left out.',
  examples: [
    { label: 'Blood glucose over time', set: { test: 'rm', comp: 'ctrl', ylab: 'Blood glucose (mmol/L)' }, data: 'Mouse\t0 min\t15 min\t30 min\t60 min\t120 min\nM1\t5.2\t12.1\t10.4\t8.0\t6.1\nM2\t4.8\t13.4\t11.8\t8.9\t5.6\nM3\t5.6\t11.2\t9.6\t7.1\t5.9\nM4\t5.1\t14.0\t12.5\t9.4\t6.4\nM5\t4.9\t12.7\t10.1\t7.7\t5.2\nM6\t5.4\t13.1\t11.6\t8.6\t6.0\nM7\t5.0\t11.9\t10.7\t8.2\t5.5\nM8\t5.3\t12.6\t11.0\t7.9\t6.3' },
    { label: 'Three conditions, non-parametric', set: { test: 'friedman', comp: 'all', ylab: 'Pain score' }, data: 'Patient\tPlacebo\tLow dose\tHigh dose\nP1\t7\t5\t3\nP2\t6\t6\t4\nP3\t8\t6\t5\nP4\t5\t4\t4\nP5\t9\t7\t4\nP6\t7\t5\t2\nP7\t6\t5\t3\nP8\t8\t7\t6\nP9\t7\t4\t3\nP10\t6\t6\t5' }
  ],
  controls: [
    { id: 'test', label: 'Test', type: 'select', full: true, options: [['rm', 'Repeated-measures ANOVA (Greenhouse–Geisser) + paired t-tests'], ['friedman', 'Friedman test + Wilcoxon signed-rank tests (non-parametric)']] },
    { id: 'comp', label: 'Compare', type: 'select', options: [['ctrl', 'Each with the first'], ['all', 'All pairs'], ['none', 'Overall test only']] },
    { id: 'err', label: 'Error bars', type: 'select', options: [['sem', 'Mean ± SEM'], ['sd', 'Mean ± SD'], ['ci', 'Mean ± 95% CI']] },
    { id: 'lines', label: 'Subjects', type: 'select', options: [['on', 'Show each subject'], ['off', 'Summary only']] },
    PAL_CTRL,
    { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'None' },
    { id: 'ylab', label: 'Y-axis label', type: 'text' }
  ],
  render(text, o, set) {
    const cols = columns(text).filter(c => c.vals.length), k = cols.length;
    if (k < 2) return { warn: 'Paste one column per time point or condition, with one row per subject.' };
    const nRows = Math.max(...cols.map(c => c.raw.length)), rows = [];
    for (let i = 0; i < nRows; i++) { const r = cols.map(c => c.raw[i]); if (r.every(v => v != null)) rows.push(r); }
    const dropped = Array.from({ length: nRows }, (_, i) => cols.map(c => c.raw[i])).filter(r => r.some(v => v != null) && r.some(v => v == null)).length;
    if (rows.length < 3) return { warn: 'At least three subjects with a value in every column are needed.' };
    const np = o.test === 'friedman', n = rows.length, names = cols.map(c => c.name);
    set('err', o.err, np);
    const byCol = names.map((_, j) => rows.map(r => r[j])), desc = byCol.map(S.describe);
    // overall test
    let omni, head;
    if (np) { const f = S.friedman(rows); omni = `χ²(${f.df}) = ${f.Q.toFixed(2)}, ${S.fmtP(f.p)}, Kendall’s W = ${f.W.toFixed(2)}`; head = `Friedman test: ${omni}`; }
    else {
      const a = S.rmAnova(rows);
      omni = k > 2 ? `F(${a.d1GG.toFixed(2)}, ${a.d2GG.toFixed(1)}) = ${a.F.toFixed(2)}, ${S.fmtP(a.pGG)}, ε = ${a.eps.toFixed(2)}, partial η² = ${a.eta2p.toFixed(2)}` : `F(${a.d1}, ${a.d2}) = ${a.F.toFixed(2)}, ${S.fmtP(a.p)}, partial η² = ${a.eta2p.toFixed(2)}`;
      head = `Repeated-measures ANOVA: ${omni}`;
    }
    // follow-up tests
    const prs = []; if (o.comp !== 'none') for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) if (o.comp === 'all' || i === 0) prs.push([i, j]);
    const pairs = prs.map(([i, j]) => {
      const a = byCol[i], b = byCol[j];
      if (np) { const r = S.wilcoxon(a, b); return { i, j, diff: S.describe(b.map((x, q) => x - a[q])).median, stat: r.W, p: r.p }; }
      const d = b.map((x, q) => x - a[q]), ds = S.describe(d), t = ds.mean / ds.sem, tc = S.tQuantile(0.05, n - 1);
      return { i, j, diff: ds.mean, ci: [ds.mean - tc * ds.sem, ds.mean + tc * ds.sem], stat: t, df: n - 1, p: S.tTwoSided(Math.abs(t), n - 1) };
    });
    const adj = S.holm(pairs.map(p => p.p)); pairs.forEach((p, q) => { p.padj = pairs.length > 1 ? adj[q] : p.p; });

    // figure
    const pal = PALS[o.pal] || PALS.muted, c = pal[1], fs = 17, W = Math.max(420, 150 + k * 95), mL = 86, mR = 20, mT = 40, PH = 330;
    const lines = names.map(nm => wrapWords(nm, 12)), mB = 30 + Math.max(...lines.map(l => l.length)) * fs * 1.2 + (o.xlab ? 34 : 0), H = mT + PH + mB;
    const cen = d => np ? d.median : d.mean, eLo = d => np ? d.q1 : d.mean - errOf(d, o.err), eHi = d => np ? d.q3 : d.mean + errOf(d, o.err);
    const showSub = o.lines !== 'off';
    const lo = Math.min(...(showSub ? rows.flat() : desc.map(eLo))), hi = Math.max(...(showSub ? rows.flat() : desc.map(eHi)));
    const { t: ticks, step } = niceTicks(Math.min(lo, lo >= 0 && lo < (hi - lo) * .5 ? 0 : lo), hi + (hi - lo) * .04), y0 = ticks[0], y1 = ticks[ticks.length - 1];
    const Y = v => mT + PH - (v - y0) / (y1 - y0) * PH, band = (W - mL - mR) / k, X = j => mL + band * (j + .5);
    let s = `<path d="M${mL},${mT + PH} H${W - mR}" stroke="${INK}" stroke-width="1.6" fill="none"/>` + yAxis(Y, ticks, step, mL, mT, PH, o.ylab, fs);
    if (showSub) rows.forEach(r => { s += `<path d="${r.map((v, j) => `${j ? 'L' : 'M'}${X(j).toFixed(1)},${Y(v).toFixed(1)}`).join('')}" fill="none" stroke="#b9b9b9" stroke-width="1.1"/>`; r.forEach((v, j) => { s += `<circle cx="${X(j).toFixed(1)}" cy="${Y(v).toFixed(1)}" r="2.8" fill="#9a9a9a"/>`; }); });
    s += `<path d="${desc.map((d, j) => `${j ? 'L' : 'M'}${X(j).toFixed(1)},${Y(cen(d)).toFixed(1)}`).join('')}" fill="none" stroke="${c}" stroke-width="3"/>`;
    desc.forEach((d, j) => { const x = X(j); s += `<path d="M${x},${Y(eLo(d))} V${Y(eHi(d))} M${x - 7},${Y(eLo(d))} H${x + 7} M${x - 7},${Y(eHi(d))} H${x + 7}" stroke="${c}" stroke-width="2"/><circle cx="${x}" cy="${Y(cen(d))}" r="6" fill="${c}" stroke="#fff" stroke-width="1.4"/>`; });
    lines.forEach((l, j) => l.forEach((w, q) => { s += txt(X(j), mT + PH + 16 + q * fs * 1.2, w, { b: 'hanging', fs: fs - 1 }); }));
    if (o.xlab) s += txt(mL + (W - mL - mR) / 2, H - 16, o.xlab, { fs });
    // stars against the first time point, above each column
    if (o.comp === 'ctrl') pairs.forEach(p => { const st = S.stars(p.padj); if (st !== 'ns' || o.ns) s += txt(X(p.j), mT - 14, st, { b: 'auto', fs: fs + 1 }); });
    const svg = svgWrap(W, H, s, o.ylab || 'Repeated measures');

    // tables and methods
    const hasCi = pairs.some(p => p.ci);
    let html = table(['Time point or condition', 'n', 'Mean', 'SD', 'SEM', 'Median', 'IQR'], desc.map((d, j) => [names[j], d.n, f3(d.mean), f3(d.sd), f3(d.sem), f3(d.median), `${f3(d.q1)} to ${f3(d.q3)}`]));
    if (pairs.length) html += table(['Comparison', np ? 'Median difference' : 'Mean difference'].concat(hasCi ? ['95% CI'] : [], [np ? 'W' : 't'], np ? [] : ['df'], ['p', pairs.length > 1 ? 'Adjusted p' : '', '']).filter(x => x !== ''),
      pairs.map(p => [`${names[p.j]} vs ${names[p.i]}`, f3(p.diff)].concat(hasCi ? [`${f3(p.ci[0])} to ${f3(p.ci[1])}`] : [], [np ? f3(p.stat) : p.stat.toFixed(2)], np ? [] : [String(p.df)], [fp(p.p)], pairs.length > 1 ? [fp(p.padj)] : [], [S.stars(p.padj)])));
    const vs = o.comp === 'all' ? 'between all pairs of time points or conditions' : `of each time point or condition against ${names[0]}`;
    let m = `${showSub ? 'Grey lines show individual subjects; ' : ''}${np ? 'points show the median with interquartile range' : `points show ${ERR_TXT[o.err]}`} (n = ${n} subjects). `;
    m += np ? `Conditions were compared with the Friedman test (${omni})` : `Conditions were compared with one-way repeated-measures ANOVA${k > 2 ? ' with the Greenhouse–Geisser correction for non-sphericity' : ''} (${omni})`;
    m += pairs.length ? `, followed by ${np ? 'two-sided Wilcoxon signed-rank tests' : 'two-tailed paired t-tests'} ${vs}${pairs.length > 1 ? ' with Holm–Bonferroni correction' : ''}.` + STAR_KEY : '.';
    const warn = dropped ? `${dropped} subject${dropped > 1 ? 's were' : ' was'} left out because ${dropped > 1 ? 'they have' : 'it has'} a missing value. A mixed-effects model can use incomplete subjects; Benchplot does not fit one yet.` : '';
    return { svg, warn, head, html, methods: m, fname: o.ylab || 'repeated measures' };
  }
};
