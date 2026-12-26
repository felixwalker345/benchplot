/* Statistics helpers: descriptive stats, Welch t-test, one-way ANOVA, Holm correction.
   Distribution functions use the regularized incomplete beta function. */
const S = (() => {
  function lgamma(x) {
    const c = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    let y = x, t = x + 5.5; t -= (x + 0.5) * Math.log(t); let s = 1.000000000190015;
    for (const k of c) s += k / ++y;
    return -t + Math.log(2.5066282746310005 * s / x);
  }
  function betacf(a, b, x) {
    const MAXIT = 300, EPS = 3e-14, FPMIN = 1e-300;
    let qab = a + b, qap = a + 1, qam = a - 1, c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN; d = 1 / d; let h = d;
    for (let m = 1; m <= MAXIT; m++) {
      const m2 = 2 * m; let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN; c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN; d = 1 / d;
      const del = d * c; h *= del; if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function ibeta(x, a, b) {
    if (x <= 0) return 0; if (x >= 1) return 1;
    const bt = Math.exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * Math.log(x) + b * Math.log(1 - x));
    return x < (a + 1) / (a + b + 2) ? bt * betacf(a, b, x) / a : 1 - bt * betacf(b, a, 1 - x) / b;
  }
  const tTwoSided = (t, df) => ibeta(df / (df + t * t), df / 2, 0.5);
  const fUpper = (F, d1, d2) => F <= 0 ? 1 : ibeta(d2 / (d2 + d1 * F), d2 / 2, d1 / 2);
  function tQuantile(p, df) { // upper-tail critical value for two-sided p (e.g. 0.05 -> t_0.975)
    let lo = 0, hi = 1000;
    for (let i = 0; i < 200; i++) { const mid = (lo + hi) / 2; if (tTwoSided(mid, df) > p) lo = mid; else hi = mid; }
    return (lo + hi) / 2;
  }
  const mean = a => a.reduce((s, v) => s + v, 0) / a.length;
  const variance = a => { const m = mean(a); return a.reduce((s, v) => s + (v - m) ** 2, 0) / (a.length - 1); };
  function quantile(sorted, q) { const pos = (sorted.length - 1) * q, lo = Math.floor(pos), hi = Math.ceil(pos); return sorted[lo] + (sorted[hi] - sorted[lo]) * (pos - lo); }
  function describe(a) {
    const n = a.length, m = mean(a), sd = n > 1 ? Math.sqrt(variance(a)) : NaN, sem = sd / Math.sqrt(n);
    const s = [...a].sort((x, y) => x - y);
    return { n, mean: m, sd, sem, ci: n > 1 ? tQuantile(0.05, n - 1) * sem : NaN, median: quantile(s, .5), q1: quantile(s, .25), q3: quantile(s, .75), min: s[0], max: s[n - 1] };
  }
  function welch(a, b) {
    const na = a.length, nb = b.length, va = variance(a), vb = variance(b);
    const se2 = va / na + vb / nb, t = (mean(a) - mean(b)) / Math.sqrt(se2);
    const df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1));
    return { t, df, p: tTwoSided(Math.abs(t), df) };
  }
  function student(a, b) {
    const na = a.length, nb = b.length, sp = ((na - 1) * variance(a) + (nb - 1) * variance(b)) / (na + nb - 2);
    const t = (mean(a) - mean(b)) / Math.sqrt(sp * (1 / na + 1 / nb)), df = na + nb - 2;
    return { t, df, p: tTwoSided(Math.abs(t), df) };
  }
  function anova(groups) {
    const all = groups.flat(), gm = mean(all), k = groups.length, N = all.length;
    const ssb = groups.reduce((s, g) => s + g.length * (mean(g) - gm) ** 2, 0);
    const ssw = groups.reduce((s, g) => { const m = mean(g); return s + g.reduce((t, v) => t + (v - m) ** 2, 0); }, 0);
    const d1 = k - 1, d2 = N - k, F = (ssb / d1) / (ssw / d2);
    return { F, d1, d2, p: fUpper(F, d1, d2) };
  }
  function holm(ps) {
    const idx = ps.map((p, i) => [p, i]).sort((a, b) => a[0] - b[0]), m = ps.length, out = new Array(m);
    let run = 0;
    idx.forEach(([p, i], r) => { run = Math.max(run, Math.min(1, (m - r) * p)); out[i] = run; });
    return out;
  }

  /* ---------- gamma / normal / chi-square ---------- */
  function gammaP(a, x) { // regularized lower incomplete gamma
    if (x <= 0) return 0;
    if (x < a + 1) { let sum = 1 / a, del = sum, ap = a; for (let n = 0; n < 500; n++) { ap++; del *= x / ap; sum += del; if (Math.abs(del) < Math.abs(sum) * 1e-15) break; } return sum * Math.exp(-x + a * Math.log(x) - lgamma(a)); }
    return 1 - gammaQcf(a, x);
  }
  function gammaQcf(a, x) {
    let b = x + 1 - a, c = 1 / 1e-300, d = 1 / b, h = d;
    for (let i = 1; i < 500; i++) { const an = -i * (i - a); b += 2; d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300; c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300; d = 1 / d; const del = d * c; h *= del; if (Math.abs(del - 1) < 1e-15) break; }
    return Math.exp(-x + a * Math.log(x) - lgamma(a)) * h;
  }
  const gammaQ = (a, x) => x <= 0 ? 1 : x < a + 1 ? 1 - gammaP(a, x) : gammaQcf(a, x);
  const chi2Upper = (x, df) => gammaQ(df / 2, x / 2);
  const normTwoSided = z => gammaQ(0.5, z * z / 2); // = erfc(|z|/sqrt2)
  function ranks(vals) { // average ranks for ties, plus tie term sum(t^3-t)
    const idx = vals.map((v, i) => [v, i]).sort((a, b) => a[0] - b[0]), r = new Array(vals.length); let ties = 0;
    for (let i = 0; i < idx.length;) { let j = i; while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++; const avg = (i + j) / 2 + 1, t = j - i + 1; if (t > 1) ties += t ** 3 - t; for (let k = i; k <= j; k++) r[idx[k][1]] = avg; i = j + 1; }
    return { r, ties };
  }
  function mannWhitney(a, b) {
    const n1 = a.length, n2 = b.length, { r, ties } = ranks([...a, ...b]);
    const R1 = r.slice(0, n1).reduce((s, v) => s + v, 0), U1 = R1 - n1 * (n1 + 1) / 2, U2 = n1 * n2 - U1;
    const U = Math.max(U1, U2);
    let p, method;
    if (ties === 0 && n1 <= 8 && n2 <= 8) { // exact distribution of U
      method = 'exact';
      const memo = new Map(); const cnt = (m, n, u) => { if (u < 0) return 0; if (m === 0 || n === 0) return u === 0 ? 1 : 0; const k = m + ',' + n + ',' + u; if (memo.has(k)) return memo.get(k); const v = cnt(m - 1, n, u - n) + cnt(m, n - 1, u); memo.set(k, v); return v; };
      let tot = 0, ge = 0; for (let u = 0; u <= n1 * n2; u++) { const c = cnt(n1, n2, u); tot += c; if (u >= U) ge += c; }
      p = Math.min(1, 2 * ge / tot);
    } else {
      method = 'normal approximation with tie and continuity corrections';
      const N = n1 + n2, mu = n1 * n2 / 2, sd = Math.sqrt(n1 * n2 / 12 * ((N + 1) - ties / (N * (N - 1))));
      const z = (U - mu - 0.5) / sd; p = Math.min(1, normTwoSided(z));
    }
    return { U: U1, p, method };
  }
  function wilcoxon(a, b) {
    const n0 = a.length, d = a.map((v, i) => v - b[i]).filter(v => v !== 0), n = d.length;
    const { r, ties } = ranks(d.map(Math.abs));
    const Wp = r.reduce((s, v, i) => s + (d[i] > 0 ? v : 0), 0), Wm = n * (n + 1) / 2 - Wp, W = Math.min(Wp, Wm);
    let p, method;
    // exact: without ties or zeros up to 50 pairs; with them, the exact distribution of the tied ranks up to 13 pairs
    if ((n <= 50 && ties === 0 && n === n0) || n0 <= 13) {
      method = 'exact';
      const r2 = r.map(v => Math.round(v * 2)), T = r2.reduce((s, v) => s + v, 0), W2 = Math.round(W * 2);
      const dist = new Array(T + 1).fill(0); dist[0] = 1;
      for (const v of r2) for (let s = T; s >= v; s--) dist[s] += dist[s - v];
      let le = 0; for (let s = 0; s <= W2; s++) le += dist[s];
      p = Math.min(1, 2 * le / 2 ** n);
    } else {
      method = 'normal approximation';
      const mu = n * (n + 1) / 4, sd = Math.sqrt(n * (n + 1) * (2 * n + 1) / 24 - ties / 48);
      p = Math.min(1, normTwoSided((W - mu) / sd));
    }
    return { W, p, n, method };
  }
  function kruskal(groups) {
    const all = groups.flat(), N = all.length, { r, ties } = ranks(all); let off = 0, H = 0; const meanRanks = [];
    for (const g of groups) { const rs = r.slice(off, off + g.length); off += g.length; const R = rs.reduce((s, v) => s + v, 0); H += R * R / g.length; meanRanks.push(R / g.length); }
    H = 12 / (N * (N + 1)) * H - 3 * (N + 1); const C = 1 - ties / (N ** 3 - N); H /= C;
    return { H, df: groups.length - 1, p: chi2Upper(H, groups.length - 1), meanRanks, N, ties };
  }
  function dunn(groups, kw, i, j) {
    const N = kw.N, s2 = (N * (N + 1) / 12 - kw.ties / (12 * (N - 1))) * (1 / groups[i].length + 1 / groups[j].length);
    const z = (kw.meanRanks[i] - kw.meanRanks[j]) / Math.sqrt(s2);
    return { z, p: normTwoSided(z) };
  }
  /* ---------- correlation / regression ---------- */
  function pearson(x, y) {
    const n = x.length, mx = mean(x), my = mean(y); let sxy = 0, sxx = 0, syy = 0;
    for (let i = 0; i < n; i++) { sxy += (x[i] - mx) * (y[i] - my); sxx += (x[i] - mx) ** 2; syy += (y[i] - my) ** 2; }
    const r = sxy / Math.sqrt(sxx * syy), df = n - 2, t = r * Math.sqrt(df / Math.max(1e-300, 1 - r * r));
    return { r, n, df, p: Math.abs(r) >= 1 ? 0 : tTwoSided(Math.abs(t), df), slope: sxy / sxx, intercept: my - sxy / sxx * mx, sxx, mx, my, r2: r * r,
      s: Math.sqrt(Math.max(0, (syy - sxy * sxy / sxx) / df)) };
  }
  function spearman(x, y) { const rp = pearson(ranks(x).r, ranks(y).r); return { rho: rp.r, p: rp.p, n: rp.n }; }
  /* ---------- contingency ---------- */
  function chi2(table, useYates) { // rows x cols counts
    const R = table.length, C = table[0].length, rs = table.map(r => r.reduce((s, v) => s + v, 0)), cs = table[0].map((_, j) => table.reduce((s, r) => s + r[j], 0)), N = rs.reduce((s, v) => s + v, 0);
    const df = (R - 1) * (C - 1), yates = df === 1 && useYates !== false; let X = 0, minE = Infinity;
    for (let i = 0; i < R; i++) for (let j = 0; j < C; j++) { const E = rs[i] * cs[j] / N; minE = Math.min(minE, E); let d = Math.abs(table[i][j] - E); if (yates) d = Math.max(0, d - 0.5); X += d * d / E; }
    return { X, df, p: chi2Upper(X, df), yates, minE, N, rs, cs };
  }
  function fisher2x2(t) {
    const [[a, b], [c, d]] = t, r1 = a + b, r2 = c + d, c1 = a + c, N = r1 + r2;
    const lf = n => lgamma(n + 1), pr = x => Math.exp(lf(r1) + lf(r2) + lf(c1) + lf(N - c1) - lf(N) - lf(x) - lf(r1 - x) - lf(c1 - x) - lf(r2 - c1 + x));
    const p0 = pr(a); let p = 0; for (let x = Math.max(0, c1 - r2); x <= Math.min(r1, c1); x++) { const q = pr(x); if (q <= p0 * (1 + 1e-7)) p += q; }
    const or = (a * d) / (b * c);
    return { p: Math.min(1, p), or };
  }
  const stars = p => p < 1e-4 ? '****' : p < 1e-3 ? '***' : p < 0.01 ? '**' : p < 0.05 ? '*' : 'ns';
  const fmtP = p => p < 1e-4 ? 'p < 0.0001' : 'p = ' + (p < 0.001 ? p.toFixed(4) : p.toFixed(3));
  return { describe, welch, student, anova, holm, stars, fmtP, tQuantile, tTwoSided, fUpper, mean, ranks, mannWhitney, wilcoxon, kruskal, dunn, pearson, spearman, chi2, fisher2x2, chi2Upper, normTwoSided };
})();
if (typeof module !== 'undefined') module.exports = S;
