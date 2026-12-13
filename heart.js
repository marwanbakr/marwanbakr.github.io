(() => {
  const canvas = document.getElementById("heart");
  const ctx = canvas.getContext("2d");
  const INK = "27,26,23", CCS = "154,47,11";
  let d, isCCS;

  function draw() {
    const dpr = window.devicePixelRatio || 1;
    const hCss = canvas.clientHeight, wCss = hCss * d.w / d.h;
    canvas.style.width = wCss + "px";
    canvas.width = Math.round(wCss * dpr);
    canvas.height = Math.round(hCss * dpr);
    const k = canvas.width / d.w;
    ctx.clearRect(0, 0, canvas.width, canvas.height);
    const r = Math.max(1.1 * dpr, 2.2 * k * 0.55);
    const pass = (ccs, color) => {
      ctx.fillStyle = color;
      ctx.beginPath();
      for (let i = 0; i < d.n; i++) {
        if (isCCS[i] !== ccs) continue;
        const x = d.x[i] * k, y = d.y[i] * k;
        ctx.moveTo(x + r, y);
        ctx.arc(x, y, r, 0, 6.2832);
      }
      ctx.fill();
    };
    pass(false, `rgba(${INK},.30)`);
    pass(true, `rgba(${CCS},.95)`);
  }

  fetch("public/data/heart.json").then(r => r.json()).then(j => {
    d = j;
    const cc = new Set(["IFT/SAN", "AVN/AV Ring", "VCS"].map(c => d.communities.indexOf(c)));
    const cp = new Set(d.populations.map((p, i) => (p === "vCM-His-Purkinje" || p.startsWith("ncCM-")) ? i : -1));
    isCCS = new Uint8Array(d.n);
    for (let i = 0; i < d.n; i++) isCCS[i] = (cc.has(d.comm[i]) || cp.has(d.pop[i])) ? 1 : 0;
    isCCS = Array.from(isCCS, v => v === 1);
    draw();
    let t; addEventListener("resize", () => { clearTimeout(t); t = setTimeout(draw, 100); });
  });
})();
