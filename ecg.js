/*
 * Static 12-lead ECG from a small forward model.
 *
 * Ventricular and atrial activation are represented as a single moving dipole H(t) = (x, y, z),
 * x = patient's left, y = inferior, z = anterior, in mV. Every lead is a fixed projection of H,
 * so axes and polarities agree across leads:
 *   limb leads    I = x, II = x/2 + 0.866 y, III = II - I, aVR = -(I+II)/2, aVL = I - II/2, aVF = II - I/2
 *   precordial    Vn = g * (sin(phi) x + cos(phi) z), phi = angle of the electrode from anterior, toward the left
 */
(function () {
  const FS = 500, DUR = 10, PAD = 2;
  const N = Math.round((DUR + 2 * PAD) * FS);
  const idx = t => (t + PAD) * FS;

  const PRECORDIAL = { // phi in degrees, gain
    V1: [-40, 1.6], V2: [-5, 1.9], V3: [30, 1.9], V4: [60, 1.7], V5: [85, 1.5], V6: [105, 1.4]
  };

  function rng(seed) {
    let s = seed >>> 0;
    return () => (s = (Math.imul(s, 1664525) + 1013904223) >>> 0) / 4294967296;
  }
  const newH = () => ({ x: new Float32Array(N), y: new Float32Array(N), z: new Float32Array(N) });

  function pulse(H, c, sL, sR, v) {
    const a = Math.max(0, Math.floor(idx(c - 4 * sL))), b = Math.min(N - 1, Math.ceil(idx(c + 4 * sR)));
    for (let i = a; i <= b; i++) {
      const d = i / FS - PAD - c, s = d < 0 ? sL : sR, g = Math.exp(-0.5 * d * d / (s * s));
      H.x[i] += g * v[0]; H.y[i] += g * v[1]; H.z[i] += g * v[2];
    }
  }
  function signal(H, fn, v) {
    for (let i = 0; i < N; i++) { const f = fn(i / FS - PAD); H.x[i] += f * v[0]; H.y[i] += f * v[1]; H.z[i] += f * v[2]; }
  }
  const scale = (v, k) => v.map(a => a * k);

  // ---- atrial activity -------------------------------------------------------------------
  // right atrium first (anterior), then left atrium (posterior): biphasic P in V1, upright in I, II, aVF
  function addP(H, t0, k = 1) {
    pulse(H, t0 + 0.035, 0.022, 0.022, scale([0.03, 0.10, 0.08], k));
    pulse(H, t0 + 0.078, 0.020, 0.022, scale([0.06, 0.06, -0.04], k));
  }

  // ---- ventricular activation ------------------------------------------------------------
  // septum (left to right, anterior), main left ventricular free wall, then basal posterior forces
  const NARROW = { s: [-0.20, 0.08, 0.28], m: [1.00, 1.10, -0.50], t: [-0.18, -0.10, -0.22], T: [0.45, 0.50, 0.15] };
  function addNarrow(H, t0, rr, k = 1) {
    pulse(H, t0 + 0.012, 0.008, 0.008, scale(NARROW.s, k));
    pulse(H, t0 + 0.040, 0.012, 0.013, scale(NARROW.m, k));
    pulse(H, t0 + 0.068, 0.010, 0.010, scale(NARROW.t, k));
    const qt = 0.27 * Math.min(1.05, Math.max(0.6, Math.sqrt(rr)));
    pulse(H, t0 + qt, 0.058, 0.040, NARROW.T);
  }
  // wide complexes: slow cell-to-cell conduction, so a long, slurred QRS with a discordant T
  function addWide(H, t0, spec, k = 1) {
    const w = spec.w || 1;
    pulse(H, t0 + 0.022, 0.018 * w, 0.018 * w, scale(spec.a, k));
    pulse(H, t0 + 0.064, 0.024 * w, 0.026 * w, scale(spec.b, k));
    pulse(H, t0 + 0.108, 0.024 * w, 0.026 * w, scale(spec.c, k));
    pulse(H, t0 + 0.26, 0.055, 0.040, scale(spec.b, -0.18 * k));
  }
  // LBBB-like, inferior axis (right ventricular outflow origin): QS in V1, tall R in II, III, aVF
  const VT = { w: 0.9, a: [0.10, 0.25, -0.15], b: [0.45, 1.60, -0.90], c: [0.12, 0.30, -0.25] };
  // RBBB-like, superior axis idioventricular escape: R in V1, negative in II, III, aVF
  const ESC = { w: 1.25, a: [0.05, -0.10, 0.20], b: [0.15, -0.50, 0.90], c: [-0.05, -0.20, 0.30] };

  // ---- rhythms ---------------------------------------------------------------------------
  const RHYTHMS = {
    sinus(H) { // 60 bpm, PR 160 ms
      for (let k = -2; k < 13; k++) { const p = k * 1.0 + 0.05; addP(H, p); addNarrow(H, p + 0.16, 1.0); }
    },
    afib(H, r) { // no P waves, fibrillatory baseline, irregularly irregular narrow QRS at about 110 bpm
      const comp = [];
      for (let i = 0; i < 6; i++) comp.push({ f: 5.8 + r() * 3.6, ph: r() * 6.283, m: 0.15 + r() * 0.5, mp: r() * 6.283, a: 0.4 + r() * 0.6 });
      signal(H, t => comp.reduce((s, c) => s + c.a * (0.55 + 0.45 * Math.sin(6.283 * c.m * t + c.mp)) * Math.sin(6.283 * c.f * t + c.ph), 0) / 3.2,
        [0.0, 0.03, 0.10]);
      let t = -1.2, prev = 0.7;
      while (t < DUR + 1.5) {
        const rr = Math.min(1.1, 0.32 - Math.log(1 - r()) * 0.24);
        addNarrow(H, t, prev); prev = rr; t += rr;
      }
    },
    flutter(H) { // 300 per minute sawtooth, fixed 4:1 block (75 bpm)
      const cyc = 0.2;
      // smooth sawtooth: slow ramp, quicker return, first four harmonics only so the peaks are rounded
      signal(H, t => { const x = 6.2832 * t / cyc; return -(Math.sin(x) + 0.5 * Math.sin(2 * x) + 0.33 * Math.sin(3 * x) + 0.25 * Math.sin(4 * x)) / 1.45; }, [-0.19, -0.29, 0.16]);
      for (let k = -2; k < 15; k++) addNarrow(H, k * 0.8 + 0.1, 0.8);
    },
    vt(H) { // wide regular complexes at 180 bpm; the sinus node carries on independently at about 72 bpm
      for (let k = -2; k < 12; k++) addP(H, k * 0.83 + 0.21, 0.9);
      for (let k = -6; k < 33; k++) addWide(H, k * (60 / 180) + 0.12, VT, 1);
    },
    chb(H) { // regular P waves at 75 bpm, unrelated slow wide escape QRS at 30 bpm
      for (let k = -4; k < 15; k++) addP(H, k * 0.8 + 0.15);
      for (let k = -2; k < 7; k++) addWide(H, k * 2.0 + 0.55, ESC, 1);
    }
  };

  function leadsFrom(H) {
    const L = {};
    ['I', 'II', 'III', 'aVR', 'aVL', 'aVF'].forEach(n => L[n] = new Float32Array(N));
    Object.keys(PRECORDIAL).forEach(n => L[n] = new Float32Array(N));
    for (let i = 0; i < N; i++) {
      const I = H.x[i], II = 0.5 * H.x[i] + 0.866 * H.y[i];
      L.I[i] = I; L.II[i] = II; L.III[i] = II - I;
      L.aVR[i] = -(I + II) / 2; L.aVL[i] = I - II / 2; L.aVF[i] = II - I / 2;
    }
    for (const n in PRECORDIAL) {
      const [deg, g] = PRECORDIAL[n], s = Math.sin(deg * Math.PI / 180), c = Math.cos(deg * Math.PI / 180);
      for (let i = 0; i < N; i++) L[n][i] = g * (s * H.x[i] + c * H.z[i]);
    }
    return L;
  }

  function synth(name, seed = 11) {
    const H = newH();
    RHYTHMS[name](H, rng(seed));
    return { name, leads: leadsFrom(H) };
  }

  // ---- paper -----------------------------------------------------------------------------
  const PW = 262, PH = 166, COLW = 62.5, LM = 11, ROWH = 37, TOP = 14;
  const COLS = [['I', 'II', 'III'], ['aVR', 'aVL', 'aVF'], ['V1', 'V2', 'V3'], ['V4', 'V5', 'V6']];

  function render(canvas, sig, o = {}) {
    o = Object.assign({ mode: 'cover', minor: 0.20, major: 0.34, ink: 0.9, label: 0.6, grid: '214,110,112', inkRGB: '27,26,23' }, o);
    const dpr = window.devicePixelRatio || 1;
    const W = canvas.clientWidth, H = canvas.clientHeight;
    canvas.width = Math.round(W * dpr); canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    const ppm = o.mode === 'fit' ? Math.min(W / PW, H / PH) : Math.max(W / PW, H / PH, 2.2);
    const ox = (W - PW * ppm) / 2, oy = (H - PH * ppm) / 2;
    const X = mm => ox + mm * ppm, Y = mm => oy + mm * ppm;

    // grid, 1 mm minor and 5 mm major, anchored to the paper origin and extended over the whole canvas
    const x0 = Math.floor(-ox / ppm) - 1, x1 = Math.ceil((W - ox) / ppm) + 1;
    const y0 = Math.floor(-oy / ppm) - 1, y1 = Math.ceil((H - oy) / ppm) + 1;
    ctx.lineWidth = Math.max(0.5, ppm * 0.07);
    ctx.strokeStyle = `rgba(${o.grid},${o.minor})`;
    ctx.beginPath();
    for (let m = x0; m <= x1; m++) if (m % 5) { ctx.moveTo(X(m), 0); ctx.lineTo(X(m), H); }
    for (let m = y0; m <= y1; m++) if (m % 5) { ctx.moveTo(0, Y(m)); ctx.lineTo(W, Y(m)); }
    ctx.stroke();
    ctx.lineWidth = Math.max(0.8, ppm * 0.14);
    ctx.strokeStyle = `rgba(${o.grid},${o.major})`;
    ctx.beginPath();
    for (let m = x0; m <= x1; m++) if (m % 5 === 0) { ctx.moveTo(X(m), 0); ctx.lineTo(X(m), H); }
    for (let m = y0; m <= y1; m++) if (m % 5 === 0) { ctx.moveTo(0, Y(m)); ctx.lineTo(W, Y(m)); }
    ctx.stroke();

    // traces: 25 mm/s, 10 mm/mV
    ctx.strokeStyle = `rgba(${o.inkRGB},${o.ink})`;
    ctx.lineWidth = Math.max(1, ppm * 0.24); ctx.lineJoin = 'round'; ctx.lineCap = 'round';
    ctx.fillStyle = `rgba(${o.inkRGB},${o.label})`;
    ctx.font = `${Math.max(9, ppm * 2.6)}px "IBM Plex Mono", ui-monospace, Menlo, monospace`;
    const base = r => TOP + r * ROWH + ROWH / 2 + 2;
    function trace(lead, t0, t1, xmm, r) {
      const a = Math.round(idx(t0)), b = Math.round(idx(t1)), s = sig.leads[lead], by = base(r);
      ctx.beginPath();
      for (let i = a; i <= b; i++) {
        const x = X(xmm + (i - a) / FS * 25), y = Y(by - s[i] * 10);
        i === a ? ctx.moveTo(x, y) : ctx.lineTo(x, y);
      }
      ctx.stroke();
    }
    for (let r = 0; r < 4; r++) { // 1 mV calibration pulse, 5 mm wide, at the start of every row
      const by = base(r);
      ctx.beginPath();
      ctx.moveTo(X(2), Y(by)); ctx.lineTo(X(3.5), Y(by)); ctx.lineTo(X(3.5), Y(by - 10));
      ctx.lineTo(X(8.5), Y(by - 10)); ctx.lineTo(X(8.5), Y(by)); ctx.lineTo(X(10), Y(by));
      ctx.stroke();
    }
    COLS.forEach((col, k) => col.forEach((lead, r) => {
      trace(lead, k * 2.5, (k + 1) * 2.5, LM + k * COLW, r);
      ctx.fillText(lead, X(LM + k * COLW + 1), Y(TOP + r * ROWH + 5));
      if (k) { const bx = X(LM + k * COLW); ctx.beginPath(); ctx.moveTo(bx, Y(base(r) - 3)); ctx.lineTo(bx, Y(base(r) + 3)); ctx.stroke(); }
    }));
    trace('II', 0, DUR, LM, 3);
    ctx.fillText('II', X(LM + 1), Y(TOP + 3 * ROWH + 5));
    return { ppm, ox, oy };
  }

  const api = { synth, render, FS, DUR, PAD, idx, N, rhythms: Object.keys(RHYTHMS) };
  if (typeof module !== 'undefined') module.exports = api; else window.ECG = api;
})();
