"use strict";

const millimetresPerMetre = 1000;
const crossSectionSquareMetres = 1;
const thresholdDensity = 1;
const peakDensity = 2;
const halfBaseMillimetres = 50;

const controls = document.querySelector("#controls");
const divisions = document.querySelector("#divisions");
const peakPosition = document.querySelector("#peak-position");
const peakControl = document.querySelector("#peak-control");
const peakPositionLabel = document.querySelector("#peak-position-label");
const functionLegend = document.querySelector("#function-legend");
const sampleDescription = document.querySelector("#sampling-description");
const sampleValues = document.querySelector("#sample-values");
const sampleRows = document.querySelector("#sample-rows");
const chartTemplate = document.querySelector("#chart-card");
const chartContainer = document.querySelector("#charts");

const cards = ["A", "B"].map((letter) => {
  const card = chartTemplate.content.firstElementChild.cloneNode(true);
  card.querySelector(".case-letter").textContent = letter;
  chartContainer.append(card);
  return card;
});

function metres(millimetres) {
  return millimetres / millimetresPerMetre;
}

function formatNumber(number, minimumFractionDigits = 0) {
  return number.toLocaleString("cs-CZ", { minimumFractionDigits, maximumFractionDigits: 3 });
}

function measure(divisionCount, centreMillimetres) {
  // All offered divisions and peak positions are on exact millimetres.
  const intervalMillimetres = millimetresPerMetre / divisionCount;
  const positions = Array.from({ length: divisionCount + 1 }, (_, boundary) => boundary * intervalMillimetres);
  const zeroSamples = positions.map((position) => ({ position: metres(position), density: 0 }));
  const triangleSamples = positions.map((position) => {
    const distance = Math.abs(position - centreMillimetres);
    const heightFraction = Math.max(0, halfBaseMillimetres - distance) / halfBaseMillimetres;
    return { position: metres(position), density: peakDensity * heightFraction };
  });
  return [zeroSamples, triangleSamples];
}

function knownFunctions(centreMillimetres) {
  const start = { position: 0, density: 0 };
  const end = { position: 1, density: 0 };
  const baseStart = metres(centreMillimetres - halfBaseMillimetres);
  const baseEnd = metres(centreMillimetres + halfBaseMillimetres);
  return [
    { title: "Nulový průběh", profile: [start, end] },
    {
      title: "Trojúhelníkový průběh",
      base: [baseStart, baseEnd],
      profile: [
        start,
        { position: baseStart, density: 0 },
        { position: metres(centreMillimetres), density: peakDensity },
        { position: baseEnd, density: 0 },
        end,
      ],
    },
  ];
}

function massUnderSegments(points) {
  let mass = 0;
  for (let boundary = 1; boundary < points.length; boundary += 1) {
    const left = points[boundary - 1];
    const right = points[boundary];
    mass += (right.position - left.position) * (left.density + right.density) / 2 * crossSectionSquareMetres;
  }
  return mass;
}

function setAnswer(answer, detail, status, explanation) {
  answer.dataset.result = status;
  answer.textContent = { yes: "Ano", no: "Ne", unknown: "Neznámo" }[status] ?? "";
  detail.textContent = explanation;
}

function renderCard(card, samples, known) {
  const label = card.querySelector(".case-letter");
  const title = card.querySelector("h2");
  const canvas = card.querySelector("canvas");
  const knownReading = card.querySelector(".known-reading");
  const knownMass = card.querySelector(".known-mass");
  const highestSample = samples.reduce((highest, sample) => (
    sample.density > highest.density ? sample : highest
  ));
  const { position, density } = highestSample;
  const exceeds = density > thresholdDensity;
  let sampleDetail = `Nejvyšší vzorek má ${formatNumber(density)} kg/m³.`;
  if (exceeds) {
    sampleDetail = `${formatNumber(density)} kg/m³ v bodě ${formatNumber(position)} m.`;
  } else if (density === thresholdDensity) {
    sampleDetail = "Nejvyšší vzorek leží přesně na prahu.";
  }

  card.dataset.mode = known ? "functions" : "samples";
  label.hidden = !known;
  knownReading.hidden = !known;
  knownMass.hidden = !known;
  title.textContent = known?.title ?? `Sada ${label.textContent}`;
  canvas.setAttribute("aria-label", `Graf hustoty, sada ${label.textContent}`);
  setAnswer(card.querySelector(".sample-answer"), card.querySelector(".sample-detail"), exceeds ? "yes" : "unknown", sampleDetail);
  card.querySelector(".estimated-value").textContent = `${formatNumber(massUnderSegments(samples), 3)} kg`;

  const maximum = known ? Math.max(...known.profile.map((point) => point.density)) : undefined;
  const knownStatus = known ? (maximum > thresholdDensity ? "yes" : "no") : "";
  const base = known?.base?.map((coordinate) => formatNumber(coordinate, 2)).join("–");
  const maximumDetail = known ? `Maximum ${formatNumber(maximum)} kg/m³` : "";
  const knownDetail = base ? `${maximumDetail} · základna ${base} m.` : maximumDetail;
  setAnswer(card.querySelector(".known-answer"), card.querySelector(".known-detail"), knownStatus, knownDetail);
  card.querySelector(".exact-value").textContent = known ? `${formatNumber(massUnderSegments(known.profile), 2)} kg` : "";
  drawDensityChart(canvas, samples, known?.profile, thresholdDensity);
}

function showSampleValues(firstSamples, secondSamples) {
  sampleRows.replaceChildren(...firstSamples.map((sample, boundary) => {
    const row = document.createElement("tr");
    row.insertCell().textContent = formatNumber(sample.position);
    row.insertCell().textContent = formatNumber(sample.density);
    row.insertCell().textContent = formatNumber(secondSamples[boundary].density);
    return row;
  }));
}

function render() {
  const showFunctions = controls.elements.mode.value === "functions";
  const divisionCount = Number(divisions.value);
  const centre = Number(peakPosition.value);
  const observations = measure(divisionCount, centre);
  const known = showFunctions ? knownFunctions(centre) : [];

  peakControl.hidden = !showFunctions;
  peakPositionLabel.value = showFunctions ? `${formatNumber(metres(centre), 2)} m` : "";
  peakPosition.setAttribute("aria-valuetext", peakPositionLabel.value);
  functionLegend.hidden = !showFunctions;
  const equalReadings = observations[0].every((sample, boundary) => sample.density === observations[1][boundary].density);
  const agreement = equalReadings ? " · měření se shodují" : "";
  sampleDescription.textContent = `${divisionCount + 1} vzorků v každé sadě · krok ${formatNumber(1 / divisionCount)} m${agreement}`;

  cards.forEach((card, index) => renderCard(card, observations[index], known[index]));
  showSampleValues(...observations);
}

controls.addEventListener("input", render);
controls.addEventListener("reset", () => {
  sampleValues.open = false;
  requestAnimationFrame(render);
});
new ResizeObserver(render).observe(chartContainer);
render();
