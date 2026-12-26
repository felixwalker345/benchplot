/* More statistics: normal distribution, studentized range (Tukey, Games–Howell), Dunnett,
   Welch's ANOVA, Shapiro–Wilk, repeated-measures ANOVA, Friedman, effect sizes. Adds to S. */
Object.assign(S, (() => {
  const { normTwoSided, tTwoSided, fUpper, chi2Upper, mean } = S;
  const lgamma = x => { // Lanczos (g = 7), accurate to ~1e-15
    const c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (x < 0.5) return Math.log(Math.PI / Math.abs(Math.sin(Math.PI * x))) - lgamma(1 - x);
    x -= 1; let a = c[0]; const t = x + 7.5; for (let i = 1; i < 9; i++) a += c[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  };
  function pnorm(x) { // Hart (1968) / West (2005): double precision normal CDF
    const z = Math.abs(x); let c;
    if (z > 37) c = 0;
    else {
      const e = Math.exp(-z * z / 2);
      if (z < 7.07106781186547) {
        let b = 3.52624965998911e-02 * z + 0.700383064443688; b = b * z + 6.37396220353165; b = b * z + 33.912866078383; b = b * z + 112.079291497871; b = b * z + 221.213596169931; b = b * z + 220.206867912376; c = e * b;
        b = 8.83883476483184e-02 * z + 1.75566716318264; b = b * z + 16.064177579207; b = b * z + 86.7807322029461; b = b * z + 296.564248779674; b = b * z + 637.333633378831; b = b * z + 793.826512519948; b = b * z + 440.413735824752; c /= b;
      } else { let b = z + 0.65; b = z + 4 / b; b = z + 3 / b; b = z + 2 / b; b = z + 1 / b; c = e / b / 2.506628274631; }
    }
    return x > 0 ? 1 - c : c;
  }
  function qnorm(p) { // Acklam, refined with one Newton step
    if (p <= 0) return -Infinity; if (p >= 1) return Infinity;
    const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00],
      b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01],
      c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00],
      d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    let x;
    if (p < 0.02425) { const q = Math.sqrt(-2 * Math.log(p)); x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    else if (p > 1 - 0.02425) { const q = Math.sqrt(-2 * Math.log(1 - p)); x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
    else { const q = p - 0.5, r = q * q; x = (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1); }
    const e = pnorm(x) - p, u = e * Math.sqrt(2 * Math.PI) * Math.exp(x * x / 2);
    return x - u / (1 + x * u / 2);
  }

  /* studentized range distribution: port of R's ptukey (Copenhaver & Holland 1988) */
  function wprob(w, rr, cc) {
    const nleg = 12, ihalf = 6, C1 = -30, C2 = -50, C3 = 60, bb = 8, wlar = 3, wincr1 = 2, wincr2 = 3;
    const xleg = [0.981560634246719250690549090149, 0.904117256370474856678465866119, 0.769902674194304687036893833213, 0.587317954286617447296702418941, 0.367831498998180193752691536644, 0.125233408511468915472441369464];
    const aleg = [0.047175336386511827194615961485, 0.106939325995318430960254718194, 0.160078328543346226334652529543, 0.203167426723065921749064455810, 0.233492536538354808760849898925, 0.249147045813402785000562436043];
    const qsqz = w * 0.5; if (qsqz >= bb) return 1;
    let prw = 2 * pnorm(qsqz) - 1; prw = prw >= Math.exp(C2 / cc) ? prw ** cc : 0;
    const wincr = w > wlar ? wincr1 : wincr2; let blb = qsqz; const binc = (bb - qsqz) / wincr; let bub = blb + binc, einsum = 0; const cc1 = cc - 1;
    for (let wi = 1; wi <= wincr; wi++) {
      let elsum = 0; const a = 0.5 * (bub + blb), b = 0.5 * (bub - blb);
      for (let jj = 1; jj <= nleg; jj++) {
        let j, xx; if (ihalf < jj) { j = nleg - jj + 1; xx = xleg[j - 1]; } else { j = jj; xx = -xleg[j - 1]; }
        const ac = a + b * xx, qexpo = ac * ac; if (qexpo > C3) break;
        const pplus = 2 * pnorm(ac), pminus = 2 * pnorm(ac - w);
        let rinsum = pplus * 0.5 - pminus * 0.5;
        if (rinsum >= Math.exp(C1 / cc1)) { rinsum = aleg[j - 1] * Math.exp(-0.5 * qexpo) * rinsum ** cc1; elsum += rinsum; }
      }
      elsum *= 2 * b * cc / Math.sqrt(2 * Math.PI); einsum += elsum; blb = bub; bub += binc;
    }
    prw += einsum; if (prw <= Math.exp(C1 / rr)) return 0;
    prw = prw ** rr; return prw >= 1 ? 1 : prw;
  }
  function ptukey(q, cc, df, rr = 1) { // P(range < q)
    if (q <= 0) return 0; if (!isFinite(q)) return 1;
    if (df > 25000) return wprob(q, rr, cc);
    const nlegq = 16, ihalfq = 8, eps1 = -30, eps2 = 1e-14;
    const xlegq = [0.989400934991649932596154173450, 0.944575023073232576077988415535, 0.865631202387831743880467897712, 0.755404408355003033895101194847, 0.617876244402643748446671764049, 0.458016777657227386342419442984, 0.281603550779258913230460501460, 0.950125098376374401853193354250e-1];
    const alegq = [0.271524594117540948517805724560e-1, 0.622535239386478928628438369944e-1, 0.951585116824927848099251076022e-1, 0.124628971255533872052476282192, 0.149595988816576732081501730547, 0.169156519395002538189312079030, 0.182603415044923588866763667969, 0.189450610455068496285396723208];
    const f2 = df * 0.5; let f2lf = f2 * Math.log(df) - df * Math.LN2 - lgamma(f2); const f21 = f2 - 1, ff4 = df * 0.25;
    const ulen = df <= 100 ? 1 : df <= 800 ? 0.5 : df <= 5000 ? 0.25 : 0.125; f2lf += Math.log(ulen);
    let ans = 0, otsum = 0;
    for (let i = 1; i <= 50; i++) {
      otsum = 0; const twa1 = (2 * i - 1) * ulen;
      for (let jj = 1; jj <= nlegq; jj++) {
        let j, t1;
        if (ihalfq < jj) { j = jj - ihalfq - 1; t1 = f2lf + f21 * Math.log(twa1 + xlegq[j] * ulen) - (xlegq[j] * ulen + twa1) * ff4; }
        else { j = jj - 1; t1 = f2lf + f21 * Math.log(twa1 - xlegq[j] * ulen) + (xlegq[j] * ulen - twa1) * ff4; }
        if (t1 >= eps1) {
          const qsqz = ihalfq < jj ? q * Math.sqrt((xlegq[j] * ulen + twa1) * 0.5) : q * Math.sqrt((-(xlegq[j] * ulen) + twa1) * 0.5);
          otsum += wprob(qsqz, rr, cc) * alegq[j] * Math.exp(t1);
        }
      }
      if (i * ulen >= 1 && otsum <= eps2) break;
      ans += otsum;
    }
    return Math.min(1, ans);
  }
  const bisect = (f, target, lo, hi, it = 44) => { for (let i = 0; i < it; i++) { const m = (lo + hi) / 2; if (f(m) < target) lo = m; else hi = m; } return (lo + hi) / 2; };
  const qtukey = (p, cc, df) => bisect(q => ptukey(q, cc, df), p, 0, 100);

  /* Dunnett's many-to-one: P(max_i |T_i| < t), T_i correlated through the shared control */
  function dunnettCdf(t, lam, df) {
    const sq = lam.map(l => Math.sqrt(1 - l * l));
    const inner = s => { // integrate over z ~ N(0,1), Simpson on [-8, 8]
      const Nz = 96, h = 16 / Nz; let sum = 0;
      for (let k = 0; k <= Nz; k++) {
        const z = -8 + k * h, w = k === 0 || k === Nz ? 1 : k % 2 ? 4 : 2;
        let prod = 1; for (let i = 0; i < lam.length; i++) prod *= pnorm((lam[i] * z + t * s) / sq[i]) - pnorm((lam[i] * z - t * s) / sq[i]);
        sum += w * Math.exp(-z * z / 2) * prod;
      }
      return sum * h / 3 / Math.sqrt(2 * Math.PI);
    };
    if (!isFinite(df) || df > 2000) return inner(1);
    // s = sqrt(chi2_df / df); integrate its density by Simpson
    const xmax = df + 12 * Math.sqrt(2 * df) + 40, smax = Math.sqrt(xmax / df), Ns = 120, h = smax / Ns;
    const lc = Math.log(2) + (df / 2) * Math.log(df / 2) - lgamma(df / 2);
    let sum = 0;
    for (let k = 1; k <= Ns; k++) { const s = k * h, w = k === Ns ? 1 : k % 2 ? 4 : 2, f = Math.exp(lc + (df - 1) * Math.log(s) - df * s * s / 2); if (f > 1e-14) sum += w * f * inner(s); }
    return sum * h / 3;
  }
  const dunnettP = (t, lam, df) => Math.max(0, Math.min(1, 1 - dunnettCdf(Math.abs(t), lam, df)));
  const dunnettCrit = (lam, df, alpha = 0.05) => bisect(t => dunnettCdf(t, lam, df), 1 - alpha, 0, 20);

  function welchAnova(groups) {
    const k = groups.length, n = groups.map(g => g.length), m = groups.map(mean), v = groups.map(S.describe).map(d => d.sd ** 2);
    const w = n.map((ni, i) => ni / v[i]), W = w.reduce((a, b) => a + b, 0), mw = w.reduce((s, wi, i) => s + wi * m[i], 0) / W;
    const A = w.reduce((s, wi, i) => s + wi * (m[i] - mw) ** 2, 0) / (k - 1);
    const lam = w.reduce((s, wi, i) => s + (1 - wi / W) ** 2 / (n[i] - 1), 0);
    const F = A / (1 + 2 * (k - 2) / (k * k - 1) * lam), d1 = k - 1, d2 = (k * k - 1) / (3 * lam);
    return { F, d1, d2, p: fUpper(F, d1, d2) };
  }

  /* Shapiro–Wilk W test, Royston (1995) approximation, 3 ≤ n ≤ 5000 */
  function shapiro(x) {
    const n = x.length; if (n < 3) return null;
    const s = [...x].sort((a, b) => a - b), xm = mean(s), ss = s.reduce((t, v) => t + (v - xm) ** 2, 0);
    if (ss <= 0) return null;
    let a = new Array(n).fill(0);
    if (n === 3) { a[0] = -Math.SQRT1_2; a[2] = Math.SQRT1_2; }
    else {
      const m = s.map((_, i) => qnorm((i + 1 - 0.375) / (n + 0.25))), mm = m.reduce((t, v) => t + v * v, 0), u = 1 / Math.sqrt(n);
      const an = m[n - 1] / Math.sqrt(mm) + 0.221157 * u - 0.147981 * u ** 2 - 2.071190 * u ** 3 + 4.434685 * u ** 4 - 2.706056 * u ** 5;
      if (n > 5) {
        const an1 = m[n - 2] / Math.sqrt(mm) + 0.042981 * u - 0.293762 * u ** 2 - 1.752461 * u ** 3 + 5.682633 * u ** 4 - 3.582633 * u ** 5;
        const phi = (mm - 2 * m[n - 1] ** 2 - 2 * m[n - 2] ** 2) / (1 - 2 * an ** 2 - 2 * an1 ** 2);
        a = m.map(v => v / Math.sqrt(phi)); a[n - 1] = an; a[0] = -an; a[n - 2] = an1; a[1] = -an1;
      } else {
        const phi = (mm - 2 * m[n - 1] ** 2) / (1 - 2 * an ** 2);
        a = m.map(v => v / Math.sqrt(phi)); a[n - 1] = an; a[0] = -an;
      }
    }
    const W = Math.min(1, a.reduce((t, ai, i) => t + ai * s[i], 0) ** 2 / ss);
    let p;
    if (n === 3) p = Math.max(0, Math.min(1, 6 / Math.PI * (Math.asin(Math.sqrt(W)) - Math.asin(Math.sqrt(0.75)))));
    else if (n <= 11) {
      const g = 0.459 * n - 2.273, mu = 0.5440 - 0.39978 * n + 0.025054 * n ** 2 - 0.0006714 * n ** 3, sg = Math.exp(1.3822 - 0.77857 * n + 0.062767 * n ** 2 - 0.0020322 * n ** 3);
      p = 1 - pnorm((-Math.log(g - Math.log(1 - W)) - mu) / sg);
    } else {
      const L = Math.log(n), mu = -1.5861 - 0.31082 * L - 0.083751 * L ** 2 + 0.0038915 * L ** 3, sg = Math.exp(-0.4803 - 0.082676 * L + 0.0030302 * L ** 2);
      p = 1 - pnorm((Math.log(1 - W) - mu) / sg);
    }
    return { W, p };
  }

  /* one-way repeated-measures ANOVA on complete rows; Greenhouse–Geisser epsilon */
  function rmAnova(rows) { // rows: subjects x conditions
    const n = rows.length, k = rows[0].length, gm = mean(rows.flat());
    const cm = [...Array(k).keys()].map(j => mean(rows.map(r => r[j]))), sm = rows.map(mean);
    const ssc = n * cm.reduce((s, v) => s + (v - gm) ** 2, 0), sss = k * sm.reduce((s, v) => s + (v - gm) ** 2, 0);
    const sst = rows.flat().reduce((s, v) => s + (v - gm) ** 2, 0), sse = sst - ssc - sss;
    const d1 = k - 1, d2 = (k - 1) * (n - 1), F = (ssc / d1) / (sse / d2);
    // GG epsilon from the double-centred covariance matrix of the conditions
    const cov = [...Array(k)].map((_, a) => [...Array(k)].map((_, b) => rows.reduce((s, r) => s + (r[a] - cm[a]) * (r[b] - cm[b]), 0) / (n - 1)));
    const rmn = cov.map(r => mean(r)), all = mean(rmn);
    const dc = cov.map((r, a) => r.map((v, b) => v - rmn[a] - rmn[b] + all));
    const tr = dc.reduce((s, r, a) => s + r[a], 0), tr2 = dc.reduce((s, r) => s + r.reduce((t, v) => t + v * v, 0), 0);
    const eps = Math.min(1, Math.max(1 / (k - 1), tr * tr / ((k - 1) * tr2)));
    return { F, d1, d2, p: fUpper(F, d1, d2), eps, pGG: fUpper(F, d1 * eps, d2 * eps), d1GG: d1 * eps, d2GG: d2 * eps, ssc, sse, eta2p: ssc / (ssc + sse) };
  }
  function friedman(rows) {
    const n = rows.length, k = rows[0].length; let R = new Array(k).fill(0), tiesum = 0;
    for (const r of rows) { const rk = S.ranks(r); rk.r.forEach((v, j) => R[j] += v); tiesum += rk.ties; }
    let Q = 12 / (n * k * (k + 1)) * R.reduce((s, v) => s + v * v, 0) - 3 * n * (k + 1);
    Q /= 1 - tiesum / (n * (k ** 3 - k));
    return { Q, df: k - 1, p: chi2Upper(Q, k - 1), W: Q / (n * (k - 1)) };
  }

  /* Hodges–Lehmann shift: median of all pairwise differences b − a */
  function hodgesLehmann(a, b) { const d = []; for (const x of a) for (const y of b) d.push(y - x); d.sort((p, q) => p - q); const m = d.length >> 1; return d.length % 2 ? d[m] : (d[m - 1] + d[m]) / 2; }

  return { lgamma2: lgamma, pnorm, qnorm, ptukey, qtukey, dunnettP, dunnettCrit, welchAnova, shapiro, rmAnova, friedman, hodgesLehmann };
})());
