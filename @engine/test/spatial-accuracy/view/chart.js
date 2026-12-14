"use strict";

function drawDensityChart(canvas, samples, profile, threshold) {
  const { width, height } = canvas.getBoundingClientRect();
  const left = 39;
  const right = width - 18;
  const top = 33;
  const bottom = height - 46;
  if (right <= left || bottom <= top) return;

  const pixelRatio = window.devicePixelRatio || 1;
  canvas.width = Math.round(width * pixelRatio);
  canvas.height = Math.round(height * pixelRatio);

  const context = canvas.getContext("2d");
  context.scale(pixelRatio, pixelRatio);
  const style = getComputedStyle(canvas);
  const color = (name) => style.getPropertyValue(name).trim();

  const position = (metres) => left + metres * (right - left);
  const density = (value) => bottom - value * (bottom - top) / 2.2;
  const label = (value) => value.toLocaleString("cs-CZ");

  context.font = "12px system-ui, sans-serif";
  context.fillStyle = color("--muted");
  context.textBaseline = "middle";
  context.textAlign = "left";
  context.fillText("Hustota (kg/m³)", left, 16);

  context.lineWidth = 1;
  context.strokeStyle = color("--grid");
  for (const tick of [0, 0.25, 0.5, 0.75, 1]) {
    const horizontal = position(tick);
    context.beginPath();
    context.moveTo(horizontal, top);
    context.lineTo(horizontal, bottom);
    context.stroke();
    context.textAlign = "center";
    context.fillText(label(tick), horizontal, bottom + 16);
  }

  for (const tick of [0, 0.5, 1, 1.5, 2]) {
    const vertical = density(tick);
    context.beginPath();
    context.moveTo(left, vertical);
    context.lineTo(right, vertical);
    context.stroke();
    context.textAlign = "right";
    context.fillText(label(tick), left - 11, vertical);
  }
  context.textAlign = "center";
  context.fillText("Poloha (m)", (left + right) / 2, height - 11);

  if (profile) {
    traceProfile(profile);
    context.fillStyle = color("--profile-fill");
    context.fill();
  }

  context.strokeStyle = color("--axis");
  context.beginPath();
  context.moveTo(left, top);
  context.lineTo(left, bottom);
  context.lineTo(right, bottom);
  context.stroke();

  context.strokeStyle = color("--threshold");
  context.lineWidth = 1.5;
  context.setLineDash([6, 4]);
  context.beginPath();
  context.moveTo(left, density(threshold));
  context.lineTo(right, density(threshold));
  context.stroke();
  context.setLineDash([]);

  if (profile) {
    traceProfile(profile);
    context.strokeStyle = color("--profile");
    context.lineWidth = 2.5;
    context.lineJoin = "round";
    context.stroke();
  }

  const sampleSpacing = (right - left) / (samples.length - 1);
  const radius = Math.min(4.5, sampleSpacing * 0.32);
  context.fillStyle = color("--sample");
  context.strokeStyle = color("--surface");
  context.lineWidth = radius > 3 ? 1.5 : 1;
  for (const sample of samples) {
    context.beginPath();
    context.arc(position(sample.position), density(sample.density), radius, 0, 2 * Math.PI);
    context.fill();
    context.stroke();
  }

  function traceProfile(points) {
    const [first, ...rest] = points;
    context.beginPath();
    context.moveTo(position(first.position), density(first.density));
    for (const point of rest) {
      context.lineTo(position(point.position), density(point.density));
    }
  }
}
