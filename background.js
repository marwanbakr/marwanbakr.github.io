(() => {
  const c = document.getElementById("ecg");
  let sig = ECG.synth("sinus");
  const draw = () => ECG.render(c, sig, { mode: "cover", minor: 0.16, major: 0.28, ink: 0.55, label: 0.45 });
  draw();
  if (document.fonts) document.fonts.ready.then(draw);
  let t; addEventListener("resize", () => { clearTimeout(t); t = setTimeout(draw, 120); });

  // a quick fade to the new rhythm: no sweep, nothing moves
  let swap;
  window.setECG = name => {
    clearTimeout(swap);
    c.style.opacity = 0;
    swap = setTimeout(() => {
      sig = ECG.synth(name, name === "afib" ? (Math.random() * 1e9) | 0 : 11);
      draw();
      c.style.opacity = "";
    }, 140);
  };
})();
