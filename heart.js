(() => {
  const canvas = document.getElementById("heart");
  const ctx = canvas.getContext("2d");
  const reduce = matchMedia("(prefers-reduced-motion: reduce)").matches;
  const INK = "27,26,23", CCS = "63,18,55", ACT = "155,47,127";
  const SQUEEZE = 0.015;
  // gene reveal on load: one real gene per stage, coloured by its measured expression
  const GENES = ["TTN", "MYH6", "IRX4", "BMP2"];
  const STAGE = 0.85, FINAL = 0.7;
  // how much a cell swells: a lot for gene expression, a little for electrical activation
  const GENE_GROW = 1.0, ACT_GROW = 0.2;
  let E = {}, eb, bk, bc, reveal = null;
  const labelEl = document.getElementById("gene");

  // region codes: 0 other, 1 sinoatrial, 2 atrial, 3 AV node and ring, 4 His-Purkinje, 5 ventricular
  let d, n, reg, isCCS, X, Y, cx, cy;
  let Aset, atria, AVset, Vset;               // index lists
  let dA, dAV, dV, dVT, dESC, ph, fq;    // per-dot delays and per-dot phases
  let base, k = 1, rad = 1, lit;

  function prepare(j) {
    d = j; n = d.n; X = d.x; Y = d.y;
    const cn = c => d.communities[c], pn = p => d.populations[p];
    reg = new Uint8Array(n); isCCS = new Uint8Array(n);
    for (let i = 0; i < n; i++) {
      const c = cn(d.comm[i]), p = pn(d.pop[i]);
      let r = 0;
      if (c === "VCS" || p === "vCM-His-Purkinje") r = 4;
      else if (c === "AVN/AV Ring" || p === "ncCM-AVC-like") r = 3;
      else if (c === "IFT/SAN" || p === "ncCM-IFT-like") r = 1;
      else if (c === "Left Atria" || c === "Right Atria" || p.startsWith("aCM-")) r = 2;
      else if (p.startsWith("vCM-")) r = 5;
      reg[i] = r;
      isCCS[i] = (c === "IFT/SAN" || c === "AVN/AV Ring" || c === "VCS" || p === "vCM-His-Purkinje" || p.startsWith("ncCM-")) ? 1 : 0;
    }
    const list = f => { const a = []; for (let i = 0; i < n; i++) if (f(reg[i])) a.push(i); return Int32Array.from(a); };
    Aset = list(r => r === 1 || r === 2); atria = list(r => r === 2); AVset = list(r => r === 3); Vset = list(r => r >= 4);
    const cen = r => { let sx = 0, sy = 0, m = 0; for (let i = 0; i < n; i++) if (reg[i] === r) { sx += X[i]; sy += Y[i]; m++; } return [sx / m, sy / m]; };
    const san = cen(1), av = cen(3);
    const dist = (i, p) => Math.hypot(X[i] - p[0], Y[i] - p[1]);

    dA = new Float32Array(n); dAV = new Float32Array(n); dV = new Float32Array(n); dVT = new Float32Array(n); dESC = new Float32Array(n);
    ph = new Float32Array(n); fq = new Float32Array(n);
    for (const i of Aset) {
      dA[i] = reg[i] === 1 ? dist(i, san) / 8000 : 0.02 + dist(i, san) / 3900;
      ph[i] = Math.random(); fq[i] = 2 + Math.random() * 3.5;
    }
    for (const i of AVset) dAV[i] = dist(i, av) / 2500;
    // His-Purkinje first, then ventricular myocardium by distance to the nearest His-Purkinje cell
    const hp = []; for (let i = 0; i < n; i++) if (reg[i] === 4) hp.push(i);
    const hps = hp.filter((_, q) => q % Math.max(1, Math.floor(hp.length / 250)) === 0);
    // schematic foci: right ventricular outflow (VT) and the apex (escape)
    let fvt = -1, fesc = -1;
    for (let i = 0; i < n; i++) {
      if (!d.populations[d.pop[i]].startsWith("vCM-RV")) continue;
      if (fvt < 0 || Y[i] < Y[fvt]) fvt = i;
    }
    for (let i = 0; i < n; i++) if (reg[i] === 5 && (fesc < 0 || Y[i] > Y[fesc])) fesc = i;
    for (const i of Vset) {
      if (reg[i] === 4) dV[i] = dist(i, av) / 3500;
      else {
        let m = 1e9; for (const h of hps) { const q = Math.hypot(X[i] - X[h], Y[i] - Y[h]); if (q < m) m = q; }
        dV[i] = 0.03 + m / 2200;
      }
      dVT[i] = 0.02 + Math.hypot(X[i] - X[fvt], Y[i] - Y[fvt]) / 1600;
      dESC[i] = 0.02 + Math.hypot(X[i] - X[fesc], Y[i] - Y[fesc]) / 1100;
    }
    // centre of squeeze: the ventricular mass
    let sx = 0, sy = 0, m = 0; for (let i = 0; i < n; i++) if (reg[i] === 5) { sx += X[i]; sy += Y[i]; m++; }
    cx = sx / m; cy = sy / m;
    lit = new Float32Array(n);
    bucket = [0, 1, 2, 3].map(() => new Int32Array(n));
    for (const g of GENES) E[g] = Uint8Array.from(d.expr[g]);
    eb = new Float32Array(n); bk = Array.from({ length: 8 }, () => new Int32Array(n)); bc = new Int32Array(8);
  }

  // ---- drawing ----------------------------------------------------------------------------
  function buildBase() {
    const dpr = window.devicePixelRatio || 1;
    const hCss = canvas.clientHeight, wCss = hCss * d.w / d.h;
    canvas.style.width = wCss + "px";
    canvas.width = Math.round(wCss * dpr); canvas.height = Math.round(hCss * dpr);
    k = canvas.width / d.w; rad = Math.max(1.28 * dpr, k * 1.5);
    base = document.createElement("canvas"); base.width = canvas.width; base.height = canvas.height;
    const b = base.getContext("2d");
    const pass = (ccs, color) => {
      b.fillStyle = color; b.beginPath();
      for (let i = 0; i < n; i++) { if ((isCCS[i] === 1) !== ccs) continue; const x = X[i] * k, y = Y[i] * k; b.moveTo(x + rad, y); b.arc(x, y, rad, 0, 6.2832); }
      b.fill();
    };
    pass(false, `rgba(${INK},.50)`); pass(true, `rgba(${CCS},.95)`);
  }

  let bucket = [];
  const cnt = [0, 0, 0, 0];
  function paint(contraction) {
    const sc = reduce ? 1 : 1 - SQUEEZE * Math.min(1, contraction);
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    ctx.setTransform(sc, 0, 0, sc, cx * k * (1 - sc), cy * k * (1 - sc));
    ctx.drawImage(base, 0, 0);
    cnt[0] = cnt[1] = cnt[2] = cnt[3] = 0;
    for (let i = 0; i < n; i++) {
      const a = lit[i]; if (a < 0.05) continue;
      const q = a > 0.75 ? 3 : a > 0.5 ? 2 : a > 0.25 ? 1 : 0;
      bucket[q][cnt[q]++] = i;
    }
    const alpha = [0.35, 0.55, 0.75, 0.95];
    for (let q = 0; q < 4; q++) {
      ctx.fillStyle = `rgba(${ACT},${alpha[q]})`; ctx.beginPath();
      const rr = rad * (1 + ACT_GROW * (q + 1));
      for (let m = 0; m < cnt[q]; m++) { const i = bucket[q][m], x = X[i] * k, y = Y[i] * k; ctx.moveTo(x + rr, y); ctx.arc(x, y, rr, 0, 6.2832); }
      ctx.fill();
    }
  }

  // ---- gene reveal ------------------------------------------------------------------------
  const sm = x => { x = Math.min(1, Math.max(0, x)); return x * x * (3 - 2 * x); };
  let labelTimer;
  function setLabel(g) {
    if (!labelEl) return;
    clearTimeout(labelTimer);
    labelEl.classList.remove("on");
    if (g) labelTimer = setTimeout(() => { labelEl.textContent = g; labelEl.classList.add("on"); }, 170);
  }
  function revealStep(now) {
    const el = now - reveal.t0, nS = GENES.length, total = nS * STAGE + FINAL;
    if (el >= total) { reveal = null; setLabel(null); streams = RHYTHMS.sinus(now + 0.3); last = now; return false; }
    const fin = el >= nS * STAGE;
    const s = fin ? nS - 1 : Math.max(0, Math.floor(el / STAGE));
    const blend = fin ? 1 : sm((el - s * STAGE) / 0.22);
    const f = fin ? sm((el - nS * STAGE) / FINAL) : 0;
    if (reveal.s !== (fin ? nS : s)) { reveal.s = fin ? nS : s; setLabel(fin ? null : GENES[s]); }
    const cur = E[GENES[s]], prev = s > 0 ? E[GENES[s - 1]] : null;
    bc.fill(0);
    for (let i = 0; i < n; i++) {
      const c = cur[i] / 255, p = prev ? prev[i] / 255 : 0, e = p + (c - p) * blend;
      const b = Math.min(7, (e * 8) | 0);
      bk[b][bc[b]++] = i;
    }
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    ctx.globalAlpha = 1 - f;
    for (let b = 0; b < 8; b++) {
      const t = Math.pow((b + 0.5) / 8, 0.8);
      ctx.fillStyle = `rgba(${Math.round(27 + 128 * t)},${Math.round(26 + 21 * t)},${Math.round(23 + 104 * t)},${(0.42 + 0.56 * t).toFixed(2)})`;
      const rr = rad * (1 + GENE_GROW * t);
      ctx.beginPath();
      for (let m = 0; m < bc[b]; m++) { const i = bk[b][m], x = X[i] * k, y = Y[i] * k; ctx.moveTo(x + rr, y); ctx.arc(x, y, rr, 0, 6.2832); }
      ctx.fill();
    }
    if (f > 0) { ctx.globalAlpha = f; ctx.drawImage(base, 0, 0); }
    ctx.globalAlpha = 1;
    return true;
  }

  // ---- rhythms ----------------------------------------------------------------------------
  let waves = [], streams = [], atriaMode = null, rhythm = "sinus";
  const wave = (type, t) => waves.push({ type, t });
  const expo = () => -Math.log(1 - Math.random());
  const RHYTHMS = {
    sinus: t0 => { atriaMode = null; return [{ next: t0, step: t => { wave("A", t); wave("AV", t + 0.09); wave("V", t + 0.16); return 1.0; } }]; },
    afib: t0 => { atriaMode = "af"; return [{ next: t0, step: t => { wave("AV", t); wave("V", t + 0.07); return Math.min(0.95, 0.42 + expo() * 0.14); } }]; },
    vt: t0 => { atriaMode = null; return [
      { next: t0, step: t => { wave("VT", t); return 60 / 180; } },
      { next: t0 + 0.2, step: t => { wave("A", t); return 0.83; } }]; },
    chb: t0 => { atriaMode = null; return [
      { next: t0, step: t => { wave("A", t); return 0.8; } },
      { next: t0 + 0.4, step: t => { wave("ESC", t); return 2.0; } }]; }
  };
  const pulse = x => x < 0 ? 0 : (x < 0.02 ? x / 0.02 : 1) * Math.exp(-x / 0.13);

  function setRhythm(name, now) {
    rhythm = name;
    waves = waves.filter(w => w.t <= now);
    streams = RHYTHMS[name](now + 0.05);
    if (window.setECG) window.setECG(name);
  }

  let last = 0;
  function frame(ts) {
    const now = ts / 1000;
    if (reveal) { last = now; if (revealStep(now)) { requestAnimationFrame(frame); return; } }
    if (now - last > 0.5) { waves = []; streams = RHYTHMS[rhythm](now + 0.05); }
    last = now;
    for (const s of streams) while (s.next <= now) s.next += s.step(s.next);
    waves = waves.filter(w => now - w.t < 1.1);
    lit.fill(0);
    let contraction = 0;
    for (const w of waves) {
      const tau = now - w.t; if (tau < 0) continue;
      if (w.type === "A") for (const i of Aset) { const a = pulse(tau - dA[i]); if (a > lit[i]) lit[i] = a; }
      else if (w.type === "AV") for (const i of AVset) { const a = pulse(tau - dAV[i]); if (a > lit[i]) lit[i] = a; }
      else {
        const dl = w.type === "V" ? dV : w.type === "VT" ? dVT : dESC;
        for (const i of Vset) { const a = pulse(tau - dl[i]); if (a > lit[i]) lit[i] = a; }
        const u = tau - 0.05; if (u > 0 && u < 0.3) contraction += Math.pow(Math.sin(Math.PI * u / 0.3), 2);
      }
    }
    if (atriaMode === "af") {
      for (const i of atria) { const a = Math.pow(Math.max(0, Math.sin(6.2832 * (fq[i] * now + ph[i]))), 6) * 0.9; if (a > lit[i]) lit[i] = a; }
    }
    paint(contraction);
    requestAnimationFrame(frame);
  }

  // ---- clicking: a new rhythm each time, never the same twice, sinus back every few clicks -----
  let prev = "sinus", since = 0;
  function nextRhythm() {
    const pool = ["afib", "vt", "chb"];
    let r;
    if (prev !== "sinus" && (since >= 3 || (since >= 2 && Math.random() < 0.5))) r = "sinus";
    else do r = pool[Math.floor(Math.random() * pool.length)]; while (r === prev);
    since = r === "sinus" ? 0 : since + 1; prev = r;
    return r;
  }
  function go(name) {
    if (reveal) return;
    if (reduce) { if (window.setECG) window.setECG(name); return; }
    setRhythm(name, performance.now() / 1000);
  }
  canvas.addEventListener("click", () => go(nextRhythm()));
  canvas.tabIndex = 0;
  canvas.addEventListener("keydown", e => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); go(nextRhythm()); } });
  canvas.addEventListener("rhythm", e => { prev = e.detail; go(e.detail); }); // test hook

  fetch("public/data/heart.json").then(r => r.json()).then(j => {
    prepare(j); buildBase();
    if (reduce) { lit.fill(0); paint(0); }
    else {
      const seen = sessionStorage.getItem("heartReveal") && !/[?&]reveal\b/.test(location.search);
      try { sessionStorage.setItem("heartReveal", "1"); } catch (e) {}
      if (seen) streams = RHYTHMS.sinus(performance.now() / 1000 + 0.3);
      else reveal = { t0: performance.now() / 1000 + 0.2, s: -1 };
      requestAnimationFrame(frame);
    }
    let t; addEventListener("resize", () => { clearTimeout(t); t = setTimeout(() => { buildBase(); if (reduce) paint(0); }, 100); });
  });
})();
