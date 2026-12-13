(() => {
  const c = document.getElementById("ecg");
  const draw = () => ECG.render(c, sig, { mode: "cover", minor: 0.16, major: 0.28, ink: 0.55, label: 0.45 });
  const sig = ECG.synth("sinus");
  draw();
  let t; addEventListener("resize", () => { clearTimeout(t); t = setTimeout(draw, 120); });
})();
