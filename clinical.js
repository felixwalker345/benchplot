/* Survival (Kaplan–Meier + log-rank), ROC curves (DeLong), forest plots / meta-analysis. */

const eventVal = (c, inv) => { let v; if (isNum(c)) v = toNum(c) > 0; else { const t = String(c || '').trim().toLowerCase(); if (!t) return null; v = /^(y|yes|true|dead|died|death|deceased|event|relapse|relapsed|progress|progressed|progression|recurrence|failure|1)$/.test(t); if (!v && !/^(n|no|false|alive|censored|censor|0|none|living)$/.test(t)) return null; } return inv ? !v : v; };

/* ---------- Kaplan–Meier ---------- */
function kmFit(d) {
  const s = [...d].sort((a, b) => a.t - b.t), times = [...new Set(s.map(x => x.t))]; let S = 1, gw = 0, n = s.length; const out = [{ t: 0, S: 1, lo: 1, hi: 1, n }], cens = [];
  for (const t of times) {
    const at = s.filter(x => x.t === t), dd = at.filter(x => x.e).length, cc = at.length - dd;
    if (dd) { S *= 1 - dd / n; if (n > dd) gw += dd / (n * (n - dd)); const se = S > 0 && S < 1 ? Math.sqrt(gw) / Math.abs(Math.log(S)) : 0; const lo = S > 0 && S < 1 ? S ** Math.exp(zCrit * se) : S, hi = S > 0 && S < 1 ? S ** Math.exp(-zCrit * se) : S; out.push({ t, S, lo, hi, n, d: dd }); }
    if (cc) cens.push({ t, S });
    n -= at.length;
  }
  const med = k => { const p = out.find(q => q[k] <= 0.5); return p ? p.t : NaN; };
  return { steps: out, cens, median: med('S'), medLo: med('lo'), medHi: med('hi'), tmax: s[s.length - 1].t, n: d.length, events: d.filter(x => x.e).length };
}
function logrank(groups) {
  const all = groups.flatMap((g, gi) => g.map(x => ({ ...x, gi }))), k = groups.length, times = [...new Set(all.filter(x => x.e).map(x => x.t))].sort((a, b) => a - b);
  const O = new Array(k).fill(0), E = new Array(k).fill(0), V = Array.from({ length: k }, () => new Array(k).fill(0));
  for (const t of times) {
    const nj = groups.map(g => g.filter(x => x.t >= t).length), dj = groups.map(g => g.filter(x => x.t === t && x.e).length), N = nj.reduce((a, b) => a + b, 0), D = dj.reduce((a, b) => a + b, 0);
    for (let j = 0; j < k; j++) { O[j] += dj[j]; E[j] += D * nj[j] / N; if (N > 1) for (let l = 0; l < k; l++) V[j][l] += D * (N - D) / (N - 1) * nj[j] / N * ((j === l ? 1 : 0) - nj[l] / N); }
  }
  const m = k - 1, d = O.slice(0, m).map((o, j) => o - E[j]), iv = matInv(V.slice(0, m).map(r => r.slice(0, m)));
  const chi = iv ? d.reduce((a, x, i) => a + x * iv[i].reduce((b, y, j) => b + y * d[j], 0), 0) : NaN;
  return { chi, df: m, p: S.chi2Upper(chi, m), O, E };
}
MODES.km = {
  name: 'Kaplan–Meier survival',
  hint: 'One row per patient or animal: follow-up time, event (1 = died or had the event, 0 = censored; yes/no and dead/alive also work) and group. A column named “censored” is read the other way round.',
  examples: [{ label: 'Two treatment arms', set: {}, data: EXAMPLES.km }],
  controls: [
    { id: 'ci', label: 'Show 95% confidence bands', type: 'check' },
    { id: 'risk', label: 'Show number at risk', type: 'check' },
    { id: 'xlab', label: 'X-axis label', type: 'text', ph: 'From the first row', full: true },
    { id: 'ylab', label: 'Y-axis label', type: 'text', ph: 'Survival probability', full: true }
  ],
  defaults: { risk: true },
  render(text, o) {
    const { head, rows } = parseTable(text); if (!rows.length) return { warn: 'Paste time, event and group columns to begin.' };
    const h = head.length ? head : ['Time', 'Event', 'Group'];
    let ti = findCol(h, /time|day|month|year|week|follow|^os$|^pfs$|duration|survival/i), ei = findCol(h, /event|status|dead|death|died|censor|relapse|outcome/i, [ti]), gi = findCol(h, /group|arm|treat|cohort|strat|genotype|condition/i, [ti, ei]);
    if (ti < 0) ti = 0; if (ei < 0) ei = ti === 0 ? 1 : 0; if (gi < 0 && h.length > 2) gi = [0, 1, 2].find(i => i !== ti && i !== ei);
    const inv = /censor/i.test(h[ei] || '');
    const D = rows.map(r => ({ t: toNum(r[ti]), e: eventVal(r[ei], inv), g: gi >= 0 ? (r[gi] || 'Unassigned') : 'All' })).filter(x => isFinite(x.t) && x.t >= 0 && x.e != null);
    if (D.length < 3) return { warn: 'No usable rows: check the time and event columns.' };
    const names = [...new Set(D.map(x => x.g))], G = names.map(n => D.filter(x => x.g === n)), fits = G.map(kmFit);
    const lr = names.length > 1 ? logrank(G) : null;
    const fs = 16, col = i => CAT[i % CAT.length], tmax = Math.max(...fits.map(f => f.tmax));
    const legW = Math.min(220, 40 + Math.max(...names.map(n => n.length)) * 8), mL = 150, mR = 20, W = 560 + mL - 86 + legW, mT = 20, PH = 330, riskH = o.risk ? 34 + names.length * 22 : 0, H = mT + PH + 70 + riskH;
    const xt = niceTicks(0, tmax), X = v => mL + v / xt.t[xt.t.length - 1] * (W - mL - mR - legW), Y = v => mT + PH - v * PH;
    let s = '';
    fits.forEach((f, i) => {
      const c = col(i), st = f.steps;
      if (o.ci) { let up = `M${X(0)},${Y(1)}`, dn = ''; st.forEach((p, k) => { const nx = k + 1 < st.length ? st[k + 1].t : f.tmax; up += `L${X(p.t)},${Y(p.hi)}L${X(nx)},${Y(p.hi)}`; dn = `L${X(nx)},${Y(p.lo)}L${X(p.t)},${Y(p.lo)}` + dn; }); s += `<path d="${up}${dn}Z" fill="${c}" fill-opacity=".14"/>`; }
      let d = `M${X(0)},${Y(1)}`; st.forEach((p, k) => { if (k) d += `H${X(p.t).toFixed(1)}V${Y(p.S).toFixed(1)}`; }); d += `H${X(f.tmax).toFixed(1)}`;
      s += `<path d="${d}" fill="none" stroke="${c}" stroke-width="2.4"/>`;
      f.cens.forEach(q => { s += `<path d="M${X(q.t).toFixed(1)},${Y(q.S) - 6} V${Y(q.S) + 6}" stroke="${c}" stroke-width="1.6"/>`; });
    });
    s += yAxis(Y, [0, .25, .5, .75, 1], .25, mL, mT, PH, o.ylab || 'Survival probability', fs, v => v.toFixed(2)).replace(`translate(22,`, `translate(${mL - 60},`);
    s += xAxis(X, xt.t, xt.step, mL, mT, PH, W - legW, mR, o.xlab || h[ti] || 'Time', fs);
    if (lr) s += txt(mL + 12, mT + PH - 16, `Log-rank ${S.fmtP(lr.p)}`, { a: 'start', fs: fs - 1 });
    names.forEach((n, i) => { const ly = mT + 14 + i * 24, lx = W - legW + 6; s += `<path d="M${lx},${ly} h22" stroke="${col(i)}" stroke-width="3"/>` + txt(lx + 30, ly, n, { a: 'start', fs: fs - 2 }); });
    if (o.risk) {
      const ry = mT + PH + 76; s += txt(mL - 10, ry - 20, 'Number at risk', { a: 'start', fs: fs - 2, w: 600 }).replace('x="' + (mL - 10), 'x="' + 10);
      names.forEach((n, i) => { const y = ry + i * 22; s += txt(mL - 12, y, n.length > 16 ? n.slice(0, 15) + '…' : n, { a: 'end', fs: fs - 3, fill: col(i), w: 600 }); xt.t.forEach(t => { s += txt(X(t), y, String(G[i].filter(x => x.t >= t).length), { fs: fs - 3 }); }); });
    }
    const svg = svgWrap(W, H, s, 'Kaplan–Meier curves');
    const fm = v => isFinite(v) ? f3(v) : 'not reached';
    const html = table(['Group', 'n', 'Events', 'Median survival', '95% CI'], fits.map((f, i) => [names[i], f.n, f.events, fm(f.median), `${fm(f.medLo)} to ${fm(f.medHi)}`]))
      + (lr ? table(['Log-rank test', 'Value'], [['χ²', `${lr.chi.toFixed(2)} (df ${lr.df})`], ['p', fp(lr.p)]].concat(names.map((n, i) => [`${n}: observed / expected events`, `${lr.O[i]} / ${lr.E[i].toFixed(1)}`]))) : '');
    const m = `Survival was estimated with the Kaplan–Meier method; tick marks show censored observations${o.ci ? ' and shaded bands 95% confidence intervals (log–log transformation)' : ''}. ${lr ? `Curves were compared with the log-rank test (χ²(${lr.df}) = ${lr.chi.toFixed(2)}, ${S.fmtP(lr.p)}). ` : ''}Median survival: ${fits.map((f, i) => `${names[i]} ${fm(f.median)}`).join(', ')}.`;
    return { svg, warn: inv ? 'The event column is named “censored”, so 1 is read as censored.' : '', head: lr ? `Log-rank ${S.fmtP(lr.p)}` : '', html, methods: m, fname: 'kaplan-meier' };
  }
};

/* ---------- ROC ---------- */
function rocMarker(scores, ys) {
  const all = scores.map((s, i) => ({ s, y: ys[i] })), P = all.filter(a => a.y).map(a => a.s), N = all.filter(a => !a.y).map(a => a.s), m = P.length, n = N.length;
  const rAll = S.ranks(all.map(a => a.s)).r, rP = S.ranks(P).r, rN = S.ranks(N).r;
  let pi = 0, ni = 0; const V10 = [], V01 = [];
  all.forEach((a, i) => { if (a.y) { V10.push((rAll[i] - rP[pi++]) / n); } else { V01.push(1 - (rAll[i] - rN[ni++]) / m); } });
  const auc = S.mean(V10), vr = a => { const mu = S.mean(a); return a.reduce((s, v) => s + (v - mu) ** 2, 0) / (a.length - 1); };
  const se = Math.sqrt(vr(V10) / m + vr(V01) / n);
  const th = [...new Set(all.map(a => a.s))].sort((a, b) => b - a), pts = [[0, 0]]; let best = { j: -1 };
  th.forEach(t => { const tp = P.filter(v => v >= t).length / m, fp = N.filter(v => v >= t).length / n; pts.push([fp, tp]); if (tp - fp > best.j) best = { j: tp - fp, t, sens: tp, spec: 1 - fp }; });
  return { auc, se, lo: Math.max(0, auc - zCrit * se), hi: Math.min(1, auc + zCrit * se), pts, best, V10, V01, m, n };
}
MODES.roc = {
  name: 'ROC curve',
  hint: 'One row per subject: the true outcome (1/0, or two labels such as disease/healthy) and one or more marker or model score columns. Higher scores are taken to mean the positive outcome.',
  examples: [{ label: 'Two biomarkers', set: {}, data: EXAMPLES.roc }],
  controls: [
    { id: 'pos', label: 'Positive outcome', type: 'text', ph: 'Found automatically' },
    { id: 'best', label: 'Mark the best cut-off (Youden)', type: 'check' }
  ],
  defaults: { best: true },
  render(text, o) {
    const { head, rows } = parseTable(text); if (!rows.length) return { warn: 'Paste an outcome column and at least one score column.' };
    const h = head.length ? head : rows[0].map((_, i) => 'Column ' + (i + 1)), k = h.length;
    let oi = findCol(h, /outcome|status|class|label|disease|diagnos|truth|response|case|^y$|group/i);
    if (oi < 0) oi = h.findIndex((_, i) => new Set(rows.map(r => r[i]).filter(v => v !== '' && v != null)).size === 2);
    if (oi < 0) return { warn: 'No outcome column with exactly two values was found.' };
    const labs = [...new Set(rows.map(r => r[oi]).filter(v => v !== '' && v != null))];
    if (labs.length !== 2) return { warn: `The outcome column needs exactly two values; it has ${labs.length}.` };
    let pos = o.pos && labs.includes(o.pos.trim()) ? o.pos.trim() : labs.includes('1') ? '1' : labs.find(l => /^(yes|true|pos|positive|case|disease|diseased|cancer|tumou?r|malignant|sick|dead|responder|event)$/i.test(l)) || labs[1];
    const sc = h.map((_, i) => i).filter(i => i !== oi && rows.some(r => isNum(r[i])));
    const markers = sc.map(i => { const ok = rows.filter(r => isNum(r[i]) && r[oi] !== '' && r[oi] != null); return { name: h[i], fit: rocMarker(ok.map(r => toNum(r[i])), ok.map(r => r[oi] === pos)) }; }).filter(mk => mk.fit.m > 1 && mk.fit.n > 1);
    if (!markers.length) return { warn: 'Each outcome needs at least two subjects with a score.' };
    const fs = 16, P0 = 400, mL = 76, mT = 20, legH = markers.length * 22, W = mL + P0 + 30, H = mT + P0 + 70 + legH;
    const X = v => mL + v * P0, Y = v => mT + P0 - v * P0;
    let s = `<path d="M${X(0)},${Y(0)} L${X(1)},${Y(1)}" stroke="#aaa" stroke-dasharray="4 4"/>`;
    markers.forEach((mk, i) => { const c = CAT[i % CAT.length]; s += `<path d="${mk.fit.pts.map((p, k) => `${k ? 'L' : 'M'}${X(p[0]).toFixed(1)},${Y(p[1]).toFixed(1)}`).join('')}" fill="none" stroke="${c}" stroke-width="2.4"/>`; if (o.best) s += `<circle cx="${X(1 - mk.fit.best.spec)}" cy="${Y(mk.fit.best.sens)}" r="5" fill="#fff" stroke="${c}" stroke-width="2.4"/>`; });
    const tk = [0, .2, .4, .6, .8, 1];
    s += yAxis(Y, tk, .2, mL, mT, P0, 'Sensitivity', fs, v => v.toFixed(1)) + xAxis(X, tk, .2, mL, mT, P0, mL + P0, 0, '1 − Specificity', fs, v => v.toFixed(1));
    markers.forEach((mk, i) => { const ly = mT + P0 + 72 + i * 22; s += `<path d="M${mL},${ly} h22" stroke="${CAT[i % CAT.length]}" stroke-width="3"/>` + txt(mL + 30, ly, `${mk.name}: AUC ${mk.fit.auc.toFixed(2)} (${mk.fit.lo.toFixed(2)}–${mk.fit.hi.toFixed(2)})`, { a: 'start', fs: fs - 2 }); });
    const svg = svgWrap(W, H, s, 'ROC curves');
    let cmp = [];
    if (markers.length > 1) {
      // DeLong test for each marker against the first, on subjects with both scores (same rows)
      const a = markers[0].fit;
      cmp = markers.slice(1).map(mk => { const b = mk.fit; if (b.m !== a.m || b.n !== a.n) return null; const cv = (x, y) => { const mx = S.mean(x), my = S.mean(y); return x.reduce((s2, v, i) => s2 + (v - mx) * (y[i] - my), 0) / (x.length - 1); }; const v = a.se ** 2 + b.se ** 2 - 2 * (cv(a.V10, b.V10) / a.m + cv(a.V01, b.V01) / a.n), z = (a.auc - b.auc) / Math.sqrt(v); return { name: mk.name, z, p: S.normTwoSided(z), d: a.auc - b.auc }; }).filter(Boolean);
    }
    const html = table(['Marker', 'AUC', '95% CI', 'Best cut-off (Youden)', 'Sensitivity', 'Specificity'], markers.map(mk => [mk.name, mk.fit.auc.toFixed(3), `${mk.fit.lo.toFixed(3)} to ${mk.fit.hi.toFixed(3)}`, `≥ ${f3(mk.fit.best.t)}`, (mk.fit.best.sens * 100).toFixed(1) + '%', (mk.fit.best.spec * 100).toFixed(1) + '%']))
      + (cmp.length ? table(['DeLong comparison', 'AUC difference', 'z', 'p'], cmp.map(c => [`${markers[0].name} vs ${c.name}`, c.d.toFixed(3), c.z.toFixed(2), fp(c.p)])) : '');
    const f0 = markers[0].fit;
    let m = `ROC curves for ${markers.map(mk => mk.name).join(' and ')} predicting ${h[oi]} = ${pos} (${f0.m} positive, ${f0.n} negative). AUCs are given with 95% confidence intervals by the DeLong method${o.best ? '; open circles mark the cut-off that maximises Youden’s J (sensitivity + specificity − 1)' : ''}.`;
    if (cmp.length) m += ` AUCs were compared with DeLong’s test for paired ROC curves (${cmp.map(c => `${markers[0].name} vs ${c.name}: z = ${c.z.toFixed(2)}, ${S.fmtP(c.p)}`).join('; ')}).`;
    const low = markers.filter(mk => mk.fit.auc < .5).map(mk => mk.name);
    return { svg, warn: low.length ? `${low.join(', ')} ${low.length > 1 ? 'have' : 'has'} AUC below 0.5, so lower values go with ${pos}.` : '', head: `Positive: ${pos} · ` + markers.map(mk => `${mk.name} AUC ${mk.fit.auc.toFixed(2)}`).join(' · '), html, methods: m, fname: 'ROC' };
  }
};

/* ---------- forest plot ---------- */
MODES.forest = {
  name: 'Forest plot',
  hint: 'One row per study or subgroup: a label, the estimate, and the lower and upper 95% confidence limits (for example odds ratios, hazard ratios or mean differences). Optionally pool them in a meta-analysis.',
  examples: [{ label: 'Meta-analysis of odds ratios', set: { pool: 'random', scale: 'log' }, data: EXAMPLES.forest }],
  controls: [
    { id: 'scale', label: 'Effect measure', type: 'select', options: [['log', 'Ratio (log scale, no effect = 1)'], ['lin', 'Difference (no effect = 0)']] },
    { id: 'pool', label: 'Pooled estimate', type: 'select', options: [['random', 'Random effects (DerSimonian–Laird)'], ['fixed', 'Fixed effect (inverse variance)'], ['none', 'None']] },
    { id: 'left', label: 'Label left of the line', type: 'text', ph: 'e.g. Favours treatment' },
    { id: 'right', label: 'Label right of the line', type: 'text', ph: 'e.g. Favours control' },
    { id: 'xlab', label: 'Effect label', type: 'text', ph: 'Odds ratio (95% CI)', full: true }
  ],
  defaults: { scale: 'log', pool: 'random' },
  render(text, o) {
    const { head, rows } = parseTable(text);
    const R = rows.filter(r => isNum(r[1]) && isNum(r[2]) && isNum(r[3])).map(r => ({ name: r[0] || '', e: toNum(r[1]), lo: toNum(r[2]), hi: toNum(r[3]) }));
    if (R.length < 1) return { warn: 'Paste rows of label, estimate, lower limit and upper limit.' };
    const lg = o.scale === 'log';
    if (lg && R.some(r => r.lo <= 0 || r.e <= 0)) return { warn: 'Ratios must be above zero for a log scale; choose “Difference” for differences.' };
    const T = v => lg ? Math.log(v) : v, IT = v => lg ? Math.exp(v) : v;
    R.forEach(r => { r.te = T(r.e); r.se = (T(r.hi) - T(r.lo)) / (2 * zCrit); r.w = 1 / (r.se * r.se); });
    let pool = null;
    if (o.pool !== 'none' && R.length > 1 && R.every(r => r.se > 0)) {
      const sw = R.reduce((a, r) => a + r.w, 0), fe = R.reduce((a, r) => a + r.w * r.te, 0) / sw, Q = R.reduce((a, r) => a + r.w * (r.te - fe) ** 2, 0), df = R.length - 1;
      const tau2 = Math.max(0, (Q - df) / (sw - R.reduce((a, r) => a + r.w * r.w, 0) / sw)), I2 = Q > df ? (Q - df) / Q : 0;
      R.forEach(r => { r.wu = o.pool === 'random' ? 1 / (r.se * r.se + tau2) : r.w; });
      const su = R.reduce((a, r) => a + r.wu, 0), est = R.reduce((a, r) => a + r.wu * r.te, 0) / su, se = 1 / Math.sqrt(su), z = est / se;
      pool = { est, se, z, p: S.normTwoSided(z), Q, df, pQ: S.chi2Upper(Q, df), I2, tau2, su };
    }
    const fs = 15, rowH = 28, labW = Math.min(260, Math.max(60, ...R.map(r => r.name.length)) * 7.6 + 10), PW = 300, colW = 170, wW = pool ? 70 : 0;
    const mL = labW + 20, W = mL + PW + 20 + colW + wW, mT = 46, n = R.length + (pool ? 1.6 : 0), PH = n * rowH, H = mT + PH + 74;
    let lo = Math.min(...R.map(r => T(r.lo)), lg ? 0 : 0), hi = Math.max(...R.map(r => T(r.hi)), 0);
    if (pool) { lo = Math.min(lo, pool.est - zCrit * pool.se); hi = Math.max(hi, pool.est + zCrit * pool.se); }
    const padd = (hi - lo) * .06; lo -= padd; hi += padd;
    let ticks;
    if (lg) { const cand = [0.01, 0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 4, 5, 10, 20, 50, 100]; ticks = cand.filter(v => Math.log(v) >= lo && Math.log(v) <= hi); if (ticks.length > 7) ticks = ticks.filter(v => [0.01, 0.1, 0.5, 1, 2, 10, 100, 0.2, 5].includes(v)); }
    else { const nt = niceTicks(lo, hi); ticks = nt.t; lo = Math.min(lo, ticks[0]); hi = Math.max(hi, ticks[ticks.length - 1]); }
    const X = v => mL + (v - lo) / (hi - lo) * PW, Y = i => mT + i * rowH + rowH / 2, fmt = v => f3(v);
    const maxw = Math.max(...R.map(r => pool ? r.wu : 1));
    let s = txt(10, mT - 18, head[0] || 'Study', { a: 'start', fs, w: 600 }) + txt(mL + PW + 20, mT - 18, o.xlab || (lg ? 'Ratio (95% CI)' : 'Difference (95% CI)'), { a: 'start', fs, w: 600 }) + (pool ? txt(W - 8, mT - 18, 'Weight', { a: 'end', fs, w: 600 }) : '');
    s += `<path d="M${X(T(lg ? 1 : 0))},${mT - 4} V${mT + PH}" stroke="#555"/>`;
    R.forEach((r, i) => {
      const y = Y(i), sz = 5 + 8 * Math.sqrt((pool ? r.wu : 1) / maxw);
      const x1 = Math.max(mL, X(T(r.lo))), x2 = Math.min(mL + PW, X(T(r.hi)));
      s += txt(10, y, r.name, { a: 'start', fs }) + `<path d="M${x1},${y} H${x2}" stroke="${INK}" stroke-width="1.6"/><rect x="${X(r.te) - sz / 2}" y="${y - sz / 2}" width="${sz}" height="${sz}" fill="${CAT[0]}"/>`;
      s += txt(mL + PW + 20, y, `${fmt(r.e)} (${fmt(r.lo)} to ${fmt(r.hi)})`, { a: 'start', fs: fs - 1 }) + (pool ? txt(W - 8, y, (r.wu / pool.su * 100).toFixed(1) + '%', { a: 'end', fs: fs - 1 }) : '');
    });
    if (pool) {
      const y = Y(R.length + .6), a = X(pool.est - zCrit * pool.se), b = X(pool.est + zCrit * pool.se), c = X(pool.est);
      s += `<path d="M${mL - 10},${y - rowH * .6} H${W}" stroke="#ddd"/>` + txt(10, y, `Pooled (${o.pool === 'random' ? 'random effects' : 'fixed effect'})`, { a: 'start', fs, w: 600 }) + `<path d="M${a},${y} L${c},${y - 9} L${b},${y} L${c},${y + 9} Z" fill="${INK}"/>`;
      s += txt(mL + PW + 20, y, `${fmt(IT(pool.est))} (${fmt(IT(pool.est - zCrit * pool.se))} to ${fmt(IT(pool.est + zCrit * pool.se))})`, { a: 'start', fs: fs - 1, w: 600 }) + txt(W - 8, y, '100%', { a: 'end', fs: fs - 1 });
    }
    s += `<path d="M${mL},${mT + PH} H${mL + PW}" stroke="${INK}" stroke-width="1.4"/>`;
    ticks.forEach(v => { const x = X(T(v)); s += `<path d="M${x},${mT + PH} V${mT + PH + 6}" stroke="${INK}" stroke-width="1.4"/>` + txt(x, mT + PH + 18, lg ? String(v) : fmtTick(v, niceTicks(lo, hi).step), { fs: fs - 2 }); });
    if (o.left) s += txt(X(T(lg ? 1 : 0)) - 8, mT + PH + 42, '← ' + o.left, { a: 'end', fs: fs - 2 });
    if (o.right) s += txt(X(T(lg ? 1 : 0)) + 8, mT + PH + 42, o.right + ' →', { a: 'start', fs: fs - 2 });
    if (pool) s += txt(10, H - 12, `Heterogeneity: I² = ${(pool.I2 * 100).toFixed(0)}%, τ² = ${pool.tau2.toFixed(3)}, Q(${pool.df}) = ${pool.Q.toFixed(2)}, ${S.fmtP(pool.pQ)}`, { a: 'start', fs: fs - 2 });
    const svg = svgWrap(W, H, s, 'Forest plot');
    const html = pool ? table(['Pooled estimate', 'Value'], [['Estimate (95% CI)', `${fmt(IT(pool.est))} (${fmt(IT(pool.est - zCrit * pool.se))} to ${fmt(IT(pool.est + zCrit * pool.se))})`], ['Test of overall effect', `z = ${pool.z.toFixed(2)}, ${S.fmtP(pool.p)}`], ['Heterogeneity', `Q(${pool.df}) = ${pool.Q.toFixed(2)}, ${S.fmtP(pool.pQ)}; I² = ${(pool.I2 * 100).toFixed(1)}%; τ² = ${pool.tau2.toFixed(4)}`], ['Studies', R.length]]) : table(['Rows', 'Value'], [['Estimates', R.length]]);
    const m = pool ? `Squares show each estimate with its 95% confidence interval, sized by weight. Estimates were pooled with ${o.pool === 'random' ? 'a DerSimonian–Laird random-effects' : 'an inverse-variance fixed-effect'} model${lg ? ' on the log scale' : ''}, with standard errors derived from the confidence limits (pooled ${fmt(IT(pool.est))}, 95% CI ${fmt(IT(pool.est - zCrit * pool.se))} to ${fmt(IT(pool.est + zCrit * pool.se))}, ${S.fmtP(pool.p)}; I² = ${(pool.I2 * 100).toFixed(0)}%).` : 'Squares show each estimate with its 95% confidence interval.';
    return { svg, warn: '', head: pool ? `Pooled ${fmt(IT(pool.est))}, ${S.fmtP(pool.p)}` : '', html, methods: m, fname: 'forest plot' };
  }
};
