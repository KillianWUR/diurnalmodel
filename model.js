// Port of model_functions.jl (Vialet-Chabrand): coupled photosynthesis, stomatal conductance and leaf energy balance.
// State y = [leaf temperature (°C), A (µmol m-2 s-1), gs (mol m-2 s-1)].
(function (root) {
  'use strict';

  const latentHeat = (Tk) => 1.91846e6 * Math.pow(Tk / (Tk - 33.91), 2);
  const satVap = (Tc) => 613.65 * Math.exp(17.502 * Tc / (240.97 + Tc));
  const Ta = (T, c, dHa) => Math.exp(c - dHa / (8.314e-3 * (273.15 + T)));
  const Tad = (T, c, dHa, dHd, dS) =>
    Math.exp(c - dHa / (8.314e-3 * (273.15 + T))) /
    (1.0 + Math.exp((dS * (T + 273.15) - dHd) / (8.314e-3 * (T + 273.15))));
  const NRH = (PAR, Abs, Jmax, Curv) => {
    const Q = Abs * PAR;
    return (Q + Jmax - Math.sqrt((Q + Jmax) * (Q + Jmax) - 4 * Curv * Q * Jmax)) / (2 * Curv);
  };

  function FvCB(PAR, Ci, T, Pa, Vcmax25, Jmax25, gm25, Abs, Curv, Rd25, out) {
    const Pi = Ci * Pa * 1e-6;
    const Kc = Ta(T, 35.9774, 80.99);
    const Ko = Ta(T, 12.3772, 23.72);
    const O = 21.0;
    const Km = Kc * (1.0 + O / Ko);
    const GS = Ta(T, 11.187, 24.46);
    const Vcmax = Vcmax25 * Ta(T, 26.355, 65.33);
    const Jmax = Jmax25 * Ta(T, 17.71, 43.9);
    const gm = gm25 * Tad(T, 20.01, 49.6, 437.4, 1.4);
    const Rd = Rd25 * Ta(T, 18.715, 46.39);
    const J = NRH(PAR, 0.5 * Abs, Jmax, Curv);

    const a = -1.0 / gm;
    let b = (Vcmax - Rd) / gm + Pi + Km;
    let c = Rd * (Pi + Km) - Vcmax * (Pi - GS);
    let d = b * b - 4.0 * a * c;
    const Ac = (-b + Math.sqrt(Math.max(0.0, d))) / (2.0 * a);

    b = (J / 4.0 - Rd) / gm + Pi + 2.0 * GS;
    c = Rd * (Pi + 2.0 * GS) - (J / 4.0) * (Pi - GS);
    d = b * b - 4.0 * a * c;
    const Aj = (-b + Math.sqrt(Math.max(0.0, d))) / (2.0 * a);

    out.A = Math.min(Ac, Aj);
    out.G = (Rd * Km + Vcmax * GS) / (Vcmax / Rd);
    out.Rd = Rd;
  }

  const leuning = (A, Ds, g0, g1, Cs, G, Ds0) => g0 + (g1 * A) / ((Cs - G) * (1.0 + Ds / Ds0));

  const DEFAULTS = {
    gb: 0.1, k: 800.0, Vcmax25: 141, Jmax25: 186, gm25: 3.2, Abs: 0.84, Abssw: 0.5, Curv: 0.7,
    Rd25: 1.5, tauAi: 300.0, tauAd: 1.0, kSun: 1 / ((500 / 120) * 0.47),
    g0: 0.05, g1: 11.0, Ds0: 1.5, tauGi: 900.0, tauGd: 450.0,
  };

  // env: {maxPAR, Ca, Tair, RH (fraction), Pa, T (day length in s)}
  function makeRhs(p, env) {
    const Pa = env.Pa, Tair = env.Tair, Ca = env.Ca, RH = env.RH;
    const Trefl = Tair + 1.0;
    // time-independent terms
    const rho = Pa / (287.058 * (Tair + 273.15));
    const ea = satVap(Tair) * RH;
    const SH = (0.622 * ea) / (Pa - ea);
    const Cs = 1005.0 + 1820.0 * SH;
    const gbm = (p.gb * 8.314 * (Tair + 273.15)) / Pa;
    const tmp = {};
    return function (t, y, dy) {
      const PAR = env.maxPAR * Math.sin((Math.PI / env.T) * t);
      const gsm = (y[2] * 8.314 * (Tair + 273.15)) / Pa;

      let d1 = 2.0 * 0.97 * 5.6703e-8 * (Math.pow(Trefl + 273.15, 4) - Math.pow(y[0] + 273.15, 4));
      d1 += p.Abssw * p.kSun * PAR;
      d1 -= rho * Cs * 0.92 * gbm * (y[0] - Tair);
      const lambda = latentHeat(y[0] + 273.15);
      const vpd = satVap(y[0]) - ea;
      const gtm = 1.0 / (1.0 / gsm + 1.0 / gbm);
      d1 -= ((lambda * 0.622 * rho) / Pa) * gtm * vpd;
      dy[0] = d1 / p.k;

      const gtc = 1.0 / (1.6 / y[2] + 1.37 / p.gb);
      const Ci = Ca - y[1] / gtc;
      FvCB(PAR, Ci, y[0], Pa, p.Vcmax25, p.Jmax25, p.gm25, p.Abs, p.Curv, p.Rd25, tmp);
      const A = tmp.A, G = tmp.G, Rd = tmp.Rd;
      dy[1] = (A - y[1]) / (y[1] < A ? p.tauAi : p.tauAd);

      const Csurface = Ca - (1.37 * A) / p.gb;
      const gt = 1.0 / (1.0 / p.gb + 1.0 / y[2]);
      const Ds = vpd * (1.0 - gt / p.gb) * 1e-3;
      const gs = leuning(A + Rd, Ds, p.g0, p.g1, Csurface, G, p.Ds0);
      dy[2] = (gs - y[2]) / (y[2] < gs ? p.tauGi : p.tauGd);
    };
  }

  // Dormand–Prince 5(4) with adaptive step; outputs on a fixed grid (every dtOut seconds).
  function integrate(f, y0, tEnd, dtOut, rtol, atol) {
    const n = 3;
    const nOut = Math.round(tEnd / dtOut) + 1;
    const res = [new Float64Array(nOut), new Float64Array(nOut), new Float64Array(nOut)];
    let y = Float64Array.from(y0);
    res[0][0] = y[0]; res[1][0] = y[1]; res[2][0] = y[2];

    const c2 = 1 / 5, c3 = 3 / 10, c4 = 4 / 5, c5 = 8 / 9;
    const a21 = 1 / 5;
    const a31 = 3 / 40, a32 = 9 / 40;
    const a41 = 44 / 45, a42 = -56 / 15, a43 = 32 / 9;
    const a51 = 19372 / 6561, a52 = -25360 / 2187, a53 = 64448 / 6561, a54 = -212 / 729;
    const a61 = 9017 / 3168, a62 = -355 / 33, a63 = 46732 / 5247, a64 = 49 / 176, a65 = -5103 / 18656;
    const b1 = 35 / 384, b3 = 500 / 1113, b4 = 125 / 192, b5 = -2187 / 6784, b6 = 11 / 84;
    const e1 = 71 / 57600, e3 = -71 / 16695, e4 = 71 / 1920, e5 = -17253 / 339200, e6 = 22 / 525, e7 = -1 / 40;

    const k1 = new Float64Array(n), k2 = new Float64Array(n), k3 = new Float64Array(n),
      k4 = new Float64Array(n), k5 = new Float64Array(n), k6 = new Float64Array(n), k7 = new Float64Array(n);
    const yt = new Float64Array(n), ynew = new Float64Array(n);

    let t = 0.0;
    let h = 1.0;
    f(t, y, k1);
    let steps = 0;
    for (let i = 1; i < nOut; i++) {
      const tTarget = i * dtOut;
      while (t < tTarget - 1e-12) {
        if (++steps > 5e7) throw new Error('too many steps');
        const clipped = (tTarget - t) < h;
        let hh = clipped ? tTarget - t : h;
        let rejected = false;
        let accepted = false;
        while (!accepted) {
          for (let j = 0; j < n; j++) yt[j] = y[j] + hh * a21 * k1[j];
          f(t + c2 * hh, yt, k2);
          for (let j = 0; j < n; j++) yt[j] = y[j] + hh * (a31 * k1[j] + a32 * k2[j]);
          f(t + c3 * hh, yt, k3);
          for (let j = 0; j < n; j++) yt[j] = y[j] + hh * (a41 * k1[j] + a42 * k2[j] + a43 * k3[j]);
          f(t + c4 * hh, yt, k4);
          for (let j = 0; j < n; j++) yt[j] = y[j] + hh * (a51 * k1[j] + a52 * k2[j] + a53 * k3[j] + a54 * k4[j]);
          f(t + c5 * hh, yt, k5);
          for (let j = 0; j < n; j++) yt[j] = y[j] + hh * (a61 * k1[j] + a62 * k2[j] + a63 * k3[j] + a64 * k4[j] + a65 * k5[j]);
          f(t + hh, yt, k6);
          for (let j = 0; j < n; j++) ynew[j] = y[j] + hh * (b1 * k1[j] + b3 * k3[j] + b4 * k4[j] + b5 * k5[j] + b6 * k6[j]);
          f(t + hh, ynew, k7);
          let err = 0;
          for (let j = 0; j < n; j++) {
            const e = hh * (e1 * k1[j] + e3 * k3[j] + e4 * k4[j] + e5 * k5[j] + e6 * k6[j] + e7 * k7[j]);
            const sc = atol + rtol * Math.max(Math.abs(y[j]), Math.abs(ynew[j]));
            err = Math.max(err, Math.abs(e) / sc);
          }
          const fac = err === 0 ? 5 : Math.min(5, Math.max(0.2, 0.9 * Math.pow(err, -0.2)));
          if (err <= 1) {
            accepted = true;
            t += hh;
            for (let j = 0; j < n; j++) { y[j] = ynew[j]; k1[j] = k7[j]; }
            // a step clipped by the output grid says nothing about the natural step size: keep h unless error forced it down
            if (!clipped || rejected) h = hh * fac; else h = Math.max(h, hh * fac);
          } else {
            hh *= fac;
            rejected = true;
            if (hh < 1e-9) throw new Error('step size underflow');
          }
        }
      }
      res[0][i] = y[0]; res[1][i] = y[1]; res[2][i] = y[2];
    }
    return res;
  }

  // params: overrides of DEFAULTS; env: {maxPAR, Ca, Tair, RH (fraction)}
  function simulate(params, env, opts) {
    opts = opts || {};
    const rtol = opts.rtol || 1e-8, atol = opts.atol || 1e-9;
    const e = Object.assign({ Pa: 101300.0, T: 16 * 3600.0 }, env);
    const gbs = opts.gbs || [0.2, 0.3, 0.6, 2.0];
    return gbs.map((gb) => {
      const p = Object.assign({}, DEFAULTS, params, { gb });
      const y0 = [e.Tair, -p.Rd25, p.g0];
      return integrate(makeRhs(p, e), y0, e.T, 10.0, rtol, atol);
    });
  }

  const api = { simulate, DEFAULTS };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.PhotoModel = api;
})(typeof window !== 'undefined' ? window : globalThis);
