/* S2 around Sgr A*, first post-Newtonian order. Same physics as s2orbit/model.py,
   written separately for the browser; tests/test_model.py checks that they agree.
   Units: au, Julian years, solar masses. */
(function (root) {
  const GM_SUN = (0.01720209895 * 365.25) ** 2, C = 63241.077, KMS = 4.740470, C_KMS = 299792.458;
  const BR_GAMMA = 299792458 / 2.1661e-6;
  const FIT = { mass: 4.261e6, dist: 8246.7, aMas: 125.058, e: 0.884649, inc: 134.567,
    omega: 66.263, Omega: 228.171, tPeri: 2018.379, fSP: 1, mExt: 0, plummer: 300 };

  function simulate(opts, years) {
    const p = Object.assign({}, FIT, opts), gm = GM_SUN * p.mass, a = p.aMas * p.dist / 1000;
    const period = 2 * Math.PI * Math.sqrt(a ** 3 / gm), t0 = p.tPeri - period / 2;
    const k = p.fSP * gm / C ** 2, b = p.plummer * p.dist / 1000, rApo = a * (1 + p.e);
    const gx = GM_SUN * p.mExt * (1 + (b / rApo) ** 2) ** 1.5;
    const acc = (x, y, u, v) => {
      const r2 = x * x + y * y, r = Math.sqrt(r2), r3 = r2 * r;
      const A = -gm / r3 + k / r3 * (4 * gm / r - u * u - v * v) - gx / (r2 + b * b) ** 1.5;
      const B = 4 * k * (x * u + y * v) / r3;
      return [A * x + B * u, A * y + B * v];
    };
    // RK4 with a step that shrinks as r^1.5, so pericentre gets as many steps as it needs
    const T = [], S = [], W = [];
    let t = t0, x = -rApo, y = 0, u = 0, v = -Math.sqrt(gm / a * (1 - p.e) / (1 + p.e)), w = 0;
    const end = t0 + years + 0.2;
    for (;;) {
      const g = acc(x, y, u, v), r = Math.hypot(x, y), h = x * v - y * u;
      // direction of the instantaneous pericentre, unwrapped
      let q = Math.atan2(-u * h / gm - y / r, v * h / gm - x / r);
      q += 2 * Math.PI * Math.round((w - q) / (2 * Math.PI)); w = q;
      T.push(t); S.push([x, y, u, v, g[0], g[1]]); W.push(w);
      if (t >= end) break;
      const d = 0.006 * Math.sqrt(r * r * r / gm), e = d / 2;
      const u2 = u + e * g[0], v2 = v + e * g[1], g2 = acc(x + e * u, y + e * v, u2, v2);
      const u3 = u + e * g2[0], v3 = v + e * g2[1], g3 = acc(x + e * u2, y + e * v2, u3, v3);
      const u4 = u + d * g3[0], v4 = v + d * g3[1], g4 = acc(x + d * u3, y + d * v3, u4, v4);
      x += d / 6 * (u + 2 * u2 + 2 * u3 + u4); y += d / 6 * (v + 2 * v2 + 2 * v3 + v4);
      u += d / 6 * (g[0] + 2 * g2[0] + 2 * g3[0] + g4[0]);
      v += d / 6 * (g[1] + 2 * g2[1] + 2 * g3[1] + g4[1]);
      t += d;
    }
    const D = Math.PI / 180, cw = Math.cos(p.omega * D), sw = Math.sin(p.omega * D),
      ci = Math.cos(p.inc * D), si = Math.sin(p.inc * D), cW = Math.cos(p.Omega * D), sW = Math.sin(p.Omega * D);
    const east = (m, n) => m * (sW * cw + cW * sw * ci) + n * (-sW * sw + cW * cw * ci);
    const north = (m, n) => m * (cW * cw - sW * sw * ci) + n * (-cW * sw - sW * cw * ci);
    const away = (m, n) => (m * sw + n * cw) * si;

    function at(time, boost) {
      time = Math.min(Math.max(time, t0), T[T.length - 1]);
      let lo = 0, hi = T.length - 1;
      while (hi - lo > 1) { const m = (lo + hi) >> 1; if (T[m] <= time) lo = m; else hi = m; }
      const d = T[hi] - T[lo], s = (time - T[lo]) / d, A = S[lo], B = S[hi];
      const h0 = (1 + 2 * s) * (1 - s) ** 2, h1 = s * (1 - s) ** 2, h2 = s * s * (3 - 2 * s), h3 = s * s * (s - 1);
      const f = i => h0 * A[i] + h1 * d * A[i + 2] + h2 * B[i] + h3 * d * B[i + 2];
      const X = f(0), Y = f(1), U = f(2), V = f(3), w = W[lo] + s * (W[hi] - W[lo]);
      const r = Math.hypot(X, Y), speed = Math.hypot(U, V), vr = away(U, V);
      const br = vr / C, b2 = (speed / C) ** 2, phi = gm / (r * C * C);
      const z = (1 + br) / Math.sqrt((1 - b2) * (1 - 2 * phi)) - 1;
      // `boost` > 1 draws the turn of the ellipse that many times larger; the physics is untouched
      const g = boost > 1 ? (boost - 1) * w : 0, cg = Math.cos(g), sg = Math.sin(g);
      const m = X * cg - Y * sg, n = X * sg + Y * cg;
      return { t: time, tObs: time + away(X, Y) / C, r, speed: speed * KMS, vr: vr * KMS, w,
        ra: east(m, n) / p.dist, dec: north(m, n) / p.dist, px: m, py: n, z,
        doppler: br * C_KMS, transverse: b2 / 2 * C_KMS, grav: phi * C_KMS, freq: BR_GAMMA / (1 + z) };
    }
    return { at, t0, period, a, rApo, params: p, T,
      perOrbit: 6 * Math.PI * k / (a * (1 - p.e ** 2)) };
  }
  const api = { simulate, FIT, BR_GAMMA, C_KMS };
  if (typeof module !== 'undefined') module.exports = api; else root.S2 = api;
})(this);
