R"refinement(</script>
<script>
const number = (value, digits = 3) => new Intl.NumberFormat("cs-CZ", {
  maximumFractionDigits: digits
}).format(value);
const palette = {
  ink: "#132d29", muted: "#495e58", line: "#d7dcd1", detail: "#caeed8",
  accent: "#006451", reference: "#a84520"
};

function setChart(canvas, draw) {
  function repaint() {
    const { width, height } = canvas.getBoundingClientRect();
    const scale = window.devicePixelRatio || 1;
    canvas.width = Math.round(width * scale);
    canvas.height = Math.round(height * scale);
    const context = canvas.getContext("2d");
    context.setTransform(scale, 0, 0, scale, 0, 0);
    context.font = "11px system-ui";
    draw(context, width, height);
  }
  repaint();
  chartResize.observe(canvas);
  painters.set(canvas, repaint);
}

const painters = new WeakMap();
const chartResize = new ResizeObserver(entries => {
  for (const { target } of entries) painters.get(target)?.();
});

function line(context, points, color, width) {
  context.beginPath();
  points.forEach(([horizontal, vertical], index) => {
    if (index === 0) context.moveTo(horizontal, vertical);
    else context.lineTo(horizontal, vertical);
  });
  context.strokeStyle = color;
  context.lineWidth = width;
  context.stroke();
}

function densityChart(canvas, observations, reference, cells, axis) {
  setChart(canvas, (context, width, height) => {
    const left = 30;
    const right = width - 14;
    const top = 23;
    const bottom = height - 31;
    const horizontal = coordinate => left + coordinate * (right - left);
    const vertical = density => bottom - density * (bottom - top) / axis.maximumDensity;
    const transform = points => points.map(([coordinate, density]) => [horizontal(coordinate), vertical(density)]);

    for (const cell of cells) {
      if (cell[3] === 0) continue;
      context.fillStyle = palette.detail;
      context.fillRect(horizontal(cell[0]), top, horizontal(cell[1]) - horizontal(cell[0]), bottom - top);
    }

    context.fillStyle = palette.muted;
    context.textAlign = "left";
    context.fillText("kg/m³", left, 12);
    context.textBaseline = "middle";
    context.textAlign = "right";
    for (const density of axis.densityMarks) {
      const row = vertical(density);
      line(context, [[left, row], [right, row]], palette.line, 1);
      context.fillText(number(density), left - 7, row);
    }

    context.textAlign = "center";
    for (const [coordinate] of observations) {
      const column = horizontal(coordinate);
      line(context, [[column, bottom], [column, bottom + 4]], palette.muted, 1);
      context.fillText(number(coordinate), column, bottom + 15);
    }
    context.textAlign = "right";
    context.textBaseline = "alphabetic";
    context.fillText("x · m", right, height - 3);

    const steps = cells.flatMap(([lower, upper, density]) => [[lower, density], [upper, density]]);
    if (steps.length) line(context, transform(steps), palette.accent, 1.65);
    if (reference.length) line(context, transform(reference), palette.reference, 2.2);
    context.fillStyle = palette.ink;
    for (const [column, row] of transform(observations)) {
      context.beginPath();
      context.arc(column, row, 3.8, 0, Math.PI * 2);
      context.fill();
    }
  });
}

function forceChart(canvas, loads, bodyBounds) {
  setChart(canvas, (context, width, height) => {
    const first = 27;
    const last = width - 27;
    const horizontal = coordinate =>
      first + (coordinate - bodyBounds[0]) * (last - first) / (bodyBounds[1] - bodyBounds[0]);
    const middle = height / 2;
    context.fillStyle = "#e8eee1";
    context.fillRect(first, middle - 20, last - first, 40);
    line(context, [[first, middle], [last, middle]], "#a6bab0", 1);

    const largest = Math.max(...loads.map(load => Math.abs(load.force[0])));
    for (const { position, force } of loads) {
      const origin = horizontal(position[0]);
      const direction = Math.sign(force[0]);
      const tip = origin + force[0] / largest * Math.min(last * 0.16, 65);
      line(context, [[origin, middle], [tip, middle]], palette.accent, 4);
      line(context, [[tip - direction * 10, middle - 7], [tip, middle],
        [tip - direction * 10, middle + 7]], palette.accent, 3);
      context.textAlign = "center";
      context.fillStyle = palette.ink;
      context.fillText(number(force[0]) + " N", origin, middle - 29);
      context.fillText(number(position[0]) + " m", origin, middle + 37);
    }
  });
}
</script>
)refinement"
