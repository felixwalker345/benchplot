/* Correlation / regression and counts (chi-square, Fisher) figure types. */

const zCrit = 1.959963984540054;

MODES.corr = {
  name: 'Correlation and regression', group: 'Statistical tests',
  hint: 'Two columns: X in the first, Y in the second, one row per subject or sample. Names in the first row become the axis labels.',
  examples: [
    { label: 'Age and blood pressure', set: { method: 'pearson', line: 'ci' }, data: EXAMPLES.corr }
  ],
  controls: [
    { id: 'method', label: 'Correlation', type: 'select', options: [['pearson', 'Pearson (linear)'], ['spearman', 'Spearman (rank)']] },
    { id: 'line', label: 'Line', type: 'select', options: [['ci', 'Fitted line + 95% CI'], ['fit', 'Fitted line'], ['none', 'No line']] },
    PAL_CTRL,
    { id: 'eq', label: 'Show the equation and R²', type: 'check' },
    { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'From the first row', full: true },
    { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'From the first row', full: true }
  ],
  render(text, o) {
    const cols = columns(text).filter(c => c.vals.length);
    if (cols.length < 2) return { warn: cols.length ? 'Add a second column for Y.' : 'Paste some data to begin.' };
    const x = [], y = []; cols[0].raw.forEach((v, i) => { const w = cols[1].raw[i]; if (v != null && w != null) { x.push(v); y.push(w); } });
    if (x.length < 3) return { warn: 'Correlation needs at least three complete rows.' };
    const xl = o.xlab || cols[0].name, yl = o.ylab || cols[1].name, n = x.length;
    const pr = S.pearson(x, y), sp = S.spearman(x, y), useP = o.method !== 'spearman';
    const r = useP ? pr.r : sp.rho, p = useP ? pr.p : sp.p;
    const zr = Math.atanh(Math.max(-0.999999, Math.min(0.999999, r))), se = useP ? 1 / Math.sqrt(n - 3) : Math.sqrt(1.06 / (n - 3));
    const ci = n > 3 ? [Math.tanh(zr - zCrit * se), Math.tanh(zr + zCrit * se)] : [NaN, NaN];
    const seSlope = pr.s / Math.sqrt(pr.sxx), seInt = pr.s * Math.sqrt(1 / n + pr.mx * pr.mx / pr.sxx), tc = S.tQuantile(0.05, n - 2);
    // figure
    const W = 600, mL = 86, mR = 24, mT = 30, PH = 380, mB = 70, H = mT + PH + mB, fs = 17, c = (PALS[o.pal] || PALS.muted)[1];
    const xr = niceTicks(Math.min(...x), Math.max(...x)), yr = niceTicks(Math.min(...y), Math.max(...y));
    const xa = xr.t[0], xb = xr.t[xr.t.length - 1], ya = yr.t[0], yb = yr.t[yr.t.length - 1];
    const X = v => mL + (v - xa) / (xb - xa) * (W - mL - mR), Y = v => mT + PH - (v - ya) / (yb - ya) * PH;
    let s = '';
    if (o.line !== 'none') {
      const lo = Math.min(...x), hi = Math.max(...x), N = 60, pts = [];
      for (let k = 0; k <= N; k++) { const xv = lo + (hi - lo) * k / N, yh = pr.intercept + pr.slope * xv, h = tc * pr.s * Math.sqrt(1 / n + (xv - pr.mx) ** 2 / pr.sxx); pts.push([xv, yh, h]); }
      const clipY = v => Math.max(mT, Math.min(mT + PH, Y(v)));
      if (o.line === 'ci') s += `<path d="${pts.map((q, k) => `${k ? 'L' : 'M'}${X(q[0]).toFixed(1)},${clipY(q[1] + q[2]).toFixed(1)}`).join('')}${pts.slice().reverse().map(q => `L${X(q[0]).toFixed(1)},${clipY(q[1] - q[2]).toFixed(1)}`).join('')}Z" fill="${c}" fill-opacity=".14"/>`;
      s += `<path d="M${X(lo).toFixed(1)},${Y(pr.intercept + pr.slope * lo).toFixed(1)} L${X(hi).toFixed(1)},${Y(pr.intercept + pr.slope * hi).toFixed(1)}" stroke="${c}" stroke-width="2.4"/>`;
    }
    x.forEach((v, i) => { s += `<circle cx="${X(v).toFixed(1)}" cy="${Y(y[i]).toFixed(1)}" r="5.5" fill="${c}" fill-opacity=".85" stroke="#fff" stroke-width="1.2"/>`; });
    s += yAxis(Y, yr.t, yr.step, mL, mT, PH, yl, fs) + xAxis(X, xr.t, xr.step, mL, mT, PH, W, mR, xl, fs);
    const ann = [`${useP ? 'r' : 'ρ'} = ${r.toFixed(2)}, ${S.fmtP(p)}`];
    if (o.eq && o.line !== 'none') ann.push(`y = ${f3(pr.slope)}x ${pr.intercept < 0 ? '−' : '+'} ${f3(Math.abs(pr.intercept))}, R² = ${pr.r2.toFixed(2)}`);
    const up = r >= 0; // place the note where the data are not
    ann.forEach((a, k) => { s += txt(up ? mL + 14 : W - mR - 10, mT + 10 + k * 24, a, { a: up ? 'start' : 'end', fs: fs - 1, it: false }); });
    const svg = svgWrap(W, H, s, `${yl} against ${xl}`);
    const rows = [[useP ? 'Pearson r' : 'Spearman ρ', r.toFixed(3)], ['95% CI', `${ci[0].toFixed(3)} to ${ci[1].toFixed(3)}`], ['p', fp(p)], ['n (pairs)', n]];
    if (o.line !== 'none') rows.push(['Slope ± SE', `${f3(pr.slope)} ± ${f3(seSlope)}`], ['Intercept ± SE', `${f3(pr.intercept)} ± ${f3(seInt)}`], ['R²', pr.r2.toFixed(3)]);
    let m = useP
      ? `The association between ${xl} and ${yl} was assessed with Pearson’s correlation (r = ${r.toFixed(2)}, 95% CI ${ci[0].toFixed(2)} to ${ci[1].toFixed(2)}, ${S.fmtP(p)}, n = ${n}).`
      : `The association between ${xl} and ${yl} was assessed with Spearman’s rank correlation (ρ = ${r.toFixed(2)}, ${S.fmtP(p)}, n = ${n}).`;
    if (o.line !== 'none') m += ` The line shows the least-squares linear fit (slope ${f3(pr.slope)} ± ${f3(seSlope)} SE, R² = ${pr.r2.toFixed(2)})${o.line === 'ci' ? ' with its 95% confidence band' : ''}.`;
    const warn = cols.length > 2 ? 'Only the first two columns are used.' : '';
    return { svg, warn, head: '', html: table(['Statistic', 'Value'], rows), methods: m, fname: `${yl} vs ${xl}` };
  }
};

/* ---------- counts ---------- */
function countTable(text) {
  const { head, rows } = parseTable(text);
  const body = rows.filter(r => r.some(c => isNum(c)));
  if (!body.length) return null;
  const labelled = body.every(r => !isNum(r[0]));
  const k = Math.max(...body.map(r => r.length)) - (labelled ? 1 : 0);
  const groups = Array.from({ length: k }, (_, j) => (head[j + (labelled ? 1 : 0)] || 'Group ' + (j + 1)).slice(0, 40));
  const outcomes = body.map((r, i) => labelled ? r[0] : 'Outcome ' + (i + 1));
  const m = body.map(r => groups.map((_, j) => { const c = r[j + (labelled ? 1 : 0)]; return isNum(c) ? toNum(c) : 0; }));
  return { groups, outcomes, m, title: labelled ? (head[0] || '') : '' };
}

MODES.counts = {
  name: 'Counts and proportions', group: 'Statistical tests',
  hint: 'A table of counts: groups across the top, outcomes down the first column (for example responders and non-responders). Counts, not percentages. If your groups run down the rows instead, set “Groups are in” to Rows under Analysis.',
  examples: [
    { label: 'Two groups, two outcomes', set: { test: 'auto', ylab: 'Patients (%)' }, data: 'Outcome\tPlacebo\tDrug\nResponded\t12\t28\nNo response\t25\t15' },
    { label: 'Three groups', set: { test: 'auto', ylab: 'Mice (%)' }, data: 'Outcome\tWild type\tHeterozygous\tKnockout\nTumour\t10\t20\t30\nNo tumour\t25\t15\t12' }
  ],
  controls: [
    { id: 'test', label: 'Test', type: 'select', full: true, options: [['auto', 'Automatic (Fisher’s exact when a 2 × 2 table has small counts)'], ['chi', 'Chi-square test'], ['fisher', 'Fisher’s exact test (2 × 2 only)']] },
    { id: 'gin', label: 'Groups are in', type: 'select', options: [['cols', 'Columns'], ['rows', 'Rows']] },
    { id: 'yates', label: 'Yates correction (2 × 2 chi-square)', type: 'check', full: true },
    PAL_CTRL,
    { id: 'ylab', label: 'Y-axis label', type: 'text' }
  ],
  defaults: { yates: true },
  render(text, o) {
    let T = countTable(text);
    if (!T) return { warn: 'Paste a table of counts to begin.' };
    if (o.gin === 'rows') T = { groups: T.outcomes, outcomes: T.groups, m: T.groups.map((_, j) => T.m.map(r => r[j])) };
    const { groups, outcomes, m } = T, R = outcomes.length, C = groups.length;
    if (R < 2 || C < 1) return { warn: 'The table needs at least two outcome rows.' };
    if (m.flat().some(v => v < 0 || !Number.isInteger(v))) return { warn: 'Counts must be whole numbers of zero or more.' };
    const tot = groups.map((_, j) => m.reduce((s, r) => s + r[j], 0));
    if (tot.some(t => t === 0)) return { warn: 'Each group needs at least one count.' };
    let warn = '', res = null, testName = '';
    if (C >= 2) {
      const chi = S.chi2(m, o.yates), is22 = R === 2 && C === 2;
      let useF = o.test === 'fisher' || (o.test === 'auto' && is22 && chi.minE < 5);
      if (useF && !is22) { useF = false; warn = 'Fisher’s exact test here works on 2 × 2 tables only, so the chi-square test is used.'; }
      if (!useF && chi.minE < 5) warn = (warn ? warn + ' ' : '') + `The smallest expected count is ${chi.minE.toFixed(1)}; chi-square p-values are unreliable when expected counts are below 5.`;
      if (useF) { const f = S.fisher2x2(m); res = { p: f.p, txt: `Fisher’s exact test, ${S.fmtP(f.p)}`, or: f.or }; testName = 'fisher'; }
      else { res = { p: chi.p, txt: `χ²(${chi.df}) = ${chi.X.toFixed(2)}, ${S.fmtP(chi.p)}`, chi }; testName = 'chi'; }
    } else warn = 'Add a second group to run a test.';
    // figure: 100% stacked bars
    const pal = PALS[o.pal] || PALS.muted, fs = 17;
    const colr = k => R > 1 && k === R - 1 ? '#dcdcdc' : pal[(k + 1) % pal.length];
    const labW = Math.min(170, 24 + Math.max(...outcomes.map(t => t.length)) * 8.5);
    const nameLines = groups.map(g => wrapWords(g, 13)), maxLines = Math.max(...nameLines.map(l => l.length));
    const W = Math.max(380, 110 + C * 110 + labW), mL = 86, mR = labW, mT = res ? 76 : 40, PH = 330, mB = 26 + maxLines * fs * 1.25, H = mT + PH + mB;
    const Y = v => mT + PH - v / 100 * PH, band = (W - mL - mR) / C, X = j => mL + band * (j + .5), bw = Math.min(80, band * .62);
    let s = yAxis(Y, [0, 25, 50, 75, 100], 25, mL, mT, PH, o.ylab || 'Percentage (%)', fs) + `<path d="M${mL},${mT + PH} H${W - mR + 6}" stroke="${INK}" stroke-width="1.6" fill="none"/>`;
    const mids = [];
    groups.forEach((g, j) => {
      let acc = 0; const x = X(j);
      m.forEach((r, k) => {
        const pct = r[j] / tot[j] * 100, y1 = Y(acc), y2 = Y(acc + pct);
        s += `<rect x="${x - bw / 2}" y="${y2.toFixed(1)}" width="${bw}" height="${(y1 - y2).toFixed(1)}" fill="${colr(k)}" stroke="#fff" stroke-width="1"/>`;
        if (y1 - y2 > 22) s += txt(x, (y1 + y2) / 2, `${Math.round(pct)}%`, { fs: fs - 3, fill: colr(k) === '#dcdcdc' ? INK : '#fff' });
        if (j === C - 1) mids.push((y1 + y2) / 2);
        acc += pct;
      });
      s += txt(x, mT - 12, `n = ${tot[j]}`, { fs: fs - 3, b: 'auto' });
      nameLines[j].forEach((l, k) => { s += txt(x, mT + PH + 18 + k * fs * 1.25, l, { b: 'hanging', fs: fs - 1 }); });
    });
    // outcome labels beside the last bar, kept apart
    const ly = [...mids]; for (let k = 1; k < ly.length; k++) if (ly[k - 1] - ly[k] < 20) ly[k] = ly[k - 1] - 20;
    outcomes.forEach((t, k) => { const lx = X(C - 1) + bw / 2 + 12; s += `<rect x="${lx}" y="${ly[k] - 6}" width="12" height="12" fill="${colr(k)}"/>` + txt(lx + 18, ly[k], t, { a: 'start', fs: fs - 2 }); });
    if (res) {
      if (C === 2) { const xa = X(0), xb = X(1), yv = mT - 36; s += `<path d="M${xa},${yv + 8} V${yv} H${xb} V${yv + 8}" fill="none" stroke="${INK}" stroke-width="1.5"/>` + txt((xa + xb) / 2, yv - 5, S.stars(res.p), { b: 'auto', fs: S.stars(res.p) === 'ns' ? fs - 3 : fs + 1 }); }
      else s += txt(mL, mT - 44, res.txt, { a: 'start', fs: fs - 2, b: 'auto' });
    }
    const svg = svgWrap(W, H, s, 'Counts by group');
    // tables
    const html = table(['Outcome'].concat(groups, ['Total']), m.map((r, k) => [outcomes[k]].concat(r.map((v, j) => `${v} (${(v / tot[j] * 100).toFixed(1)}%)`), [r.reduce((a, b) => a + b, 0)])).concat([['Total'].concat(tot, [tot.reduce((a, b) => a + b, 0)])]))
      + (res ? table(['Test', 'Result'], [[testName === 'fisher' ? 'Fisher’s exact test (two-sided)' : `Pearson’s chi-square${res.chi.yates ? ' with Yates correction' : ''}`, res.txt]].concat(res.or != null ? [['Odds ratio', isFinite(res.or) ? res.or.toFixed(2) : '–']] : [])) : '');
    let meth = `Bars show the percentage of each group in each outcome; numbers above the bars are group sizes.`;
    if (res) meth += testName === 'fisher' ? ` Proportions were compared with a two-sided Fisher’s exact test (${S.fmtP(res.p)}).` : ` Proportions were compared with Pearson’s chi-square test${res.chi.yates ? ' with Yates’ continuity correction' : ''} (χ²(${res.chi.df}, N = ${res.chi.N}) = ${res.chi.X.toFixed(2)}, ${S.fmtP(res.p)}).`;
    if (res && C === 2) meth += STAR_KEY;
    return { svg, warn, head: res ? res.txt : '', html, methods: meth, fname: o.ylab || 'counts' };
  }
};
