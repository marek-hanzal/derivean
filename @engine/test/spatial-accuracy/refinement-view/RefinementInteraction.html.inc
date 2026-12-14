R"refinement(<script>
const display = JSON.parse(document.querySelector("#refinement-data").textContent);
const positionSelect = document.querySelector("#peak-position");
const toleranceSelect = document.querySelector("#error-tolerance");
const panels = document.querySelector("#case-panels");
const outcomeNames = { keep: "Ponechat", refine: "Zpřesnit", unknown: "Nejisté" };

function element(tag, value, className) {
  const node = document.createElement(tag);
  if (value !== undefined) node.textContent = value;
  if (className) node.className = className;
  return node;
}

function populate(select, values, initial) {
  for (const value of values) {
    const option = element("option", number(value));
    option.value = value;
    select.append(option);
  }
  select.value = String(initial);
}

function casePanel(kind, title, observations, reference, assessment, cells, tolerance) {
  const card = element("article", undefined, "panel");
  card.dataset.case = kind;
  const heading = element("div", undefined, "panel-heading");
  const decision = element("span", outcomeNames[assessment.outcome], "decision");
  decision.dataset.outcome = assessment.outcome;
  heading.append(element("h3", title), decision);
  const figure = element("figure");
  const canvas = element("canvas");
  canvas.setAttribute("role", "img");
  canvas.setAttribute("aria-label", title + ". " + observations.map(([position, density]) =>
    number(position) + " m, " + number(density) + " kg/m³").join(". "));
  figure.append(canvas);

  let reason = kind === "quiet" ? "V celém řezu je hustota sledované složky nulová."
    : "Hrubý řez se i s vrcholem vejde do povolené chyby.";
  if (assessment.outcome === "refine") {
    reason = "Kvůli vrcholu hrubý řez překračuje povolenou chybu " + number(tolerance) + " kg/m³. Výpočet zpřesnil jeho okolí.";
  } else if (assessment.outcome === "unknown") {
    reason = "Známe jen pět bodů. Co je mezi nimi, nevíme.";
  }
  const lower = number(assessment.lower, 10);
  const upper = number(assessment.upper, 10);
  const bound = assessment.upper === null ? "Maximum neznáme"
    : "Maximum " + (lower === upper ? upper : "[" + lower + "; " + upper + "]") + " kg/m³";
  const evidence = element("p", bound, "evidence");
  if (assessment.upper !== null) evidence.title =
    "Přesné meze maxima [" + assessment.lower + "; " + assessment.upper + "] kg/m³";
  card.append(heading, figure, element("p", reason, "reason"), evidence);
  panels.append(card);
  densityChart(canvas, observations, reference, cells, display.axis);
}

function costRows(local, uniform, tolerance) {
  const table = document.querySelector("#cost-results");
  table.replaceChildren();
  for (const [label, result] of [["Místní", local], ["Rovnoměrný", uniform]]) {
    const row = element("tr");
    const heading = element("th", label);
    heading.scope = "row";
    row.append(heading, ...[result.cells.length, result.queries, result.bound, result.error, result.milliseconds]
      .map(value => element("td", number(value))));
    table.append(row);
  }
  const note = document.querySelector("#cost-note");
  const [, coordinateY, coordinateZ] = display.traceStart;
  note.textContent = "Řez podél osy X vede v Y = " + number(coordinateY) + " m a Z = " + number(coordinateZ) + " m. " +
    "Obě čtení splnila toleranci " + number(tolerance) + " kg/m³. " +
    "V rovnoměrném řezu jsou všechny úseky stejně široké jako nejjemnější místní úseky.";
}

function formatPartition(title, partition, footprints = []) {
  const parent = element("div");
  parent.append(element("h3", title));
  const parts = [
    "Objemy " + number(partition.beforePoints) + " → " + number(partition.afterPoints),
    "stav po " + number(partition.relativeSecond) + " s, revize " + partition.afterRevision,
    number(partition.evaluations) + " dílčích výpočtů za krok",
    number(partition.retainedBytes) + " B uloženého stavu",
    number(partition.copiedFieldBytes) + " B zkopírováno",
    "až " + number(partition.peakCandidateBytes) + " B pracovní paměti pro hmotu",
    "krok trval " + number(partition.milliseconds) + " ms"
  ];
  if (footprints.length) {
    parent.append(element("p", "Rozdělené objemy pokrývaly na ose x " + footprints.map(([lower, upper]) =>
      number(lower) + "–" + number(upper) + " m").join(", ")));
  }
  parent.append(element("p", parts.join(" · ")));
  return parent;
}

function update() {
  const position = display.positions[positionSelect.selectedIndex];
  const toleranceIndex = toleranceSelect.selectedIndex;
  const tolerance = display.tolerances[toleranceIndex];
  const result = position.models[toleranceIndex];
  for (const canvas of panels.querySelectorAll("canvas")) chartResize.unobserve(canvas);
  panels.replaceChildren();
  casePanel("quiet", "Doložený klid", display.quiet.observations, display.quiet.reference,
    display.quiet.evidence[toleranceIndex], [], tolerance);
  casePanel("peak", "Skrytý vrchol", position.observations, position.reference, result.evidence,
    result.local.cells, tolerance);
  casePanel("unknown", "Pouze vzorky", position.observations, [],
    display.unknownEvidence[toleranceIndex], [], tolerance);
  costRows(result.local, result.uniform, tolerance);
  const volume = position.volume;
  const densityError = partition => "Chyba po dělení " + number(partition.error, 4) + " kg/m³";
  document.querySelector("#volume-error").textContent =
    "Těleso " + volume.dimensionsMeters.map(value => number(value)).join(" × ") + " m má hmotnost " +
    number(volume.massKilograms) + " kg. Při použití jednoho průměru hustoty na objem vychází chyba " +
    number(volume.originalError, 4) + " kg/m³. Cíl pro 3D dělení je " + number(volume.target) + " kg/m³.";
  const local = formatPartition("Místní dělení hmoty", volume.local.cost, volume.changedFootprints);
  const uniform = formatPartition("Celoplošné dělení hmoty", volume.uniform.cost);
  local.append(element("p", densityError(volume.local), "evidence"));
  uniform.append(element("p", densityError(volume.uniform), "evidence"));
  document.querySelector("#partition-results").replaceChildren(local, uniform);
}

function componentText(vector, unit) {
  return "(" + vector.map(value => number(value)).join(" | ") + ") " + unit;
}

function showForce() {
  const data = display.force;
  const canvas = element("canvas");
  canvas.setAttribute("role", "img");
  canvas.setAttribute("aria-label", "Schéma dvou protilehlých sil. " + data.loads.map(load =>
    componentText(load.force, "N") + " v " + componentText(load.position, "m")).join(". "));
  document.querySelector("#load-diagram").append(canvas);
  forceChart(canvas, data.loads, data.bodyBounds);
  const list = element("dl");
  for (const [label, value] of [
    ["Výslednice", componentText(data.resultant, "N")],
    ["Moment k počátku", componentText(data.moment, "N·m")],
    ["Největší místní síla", number(data.peakLoad) + " N"],
    ["Práh zatížení", number(data.threshold) + " N"],
    ["Rozhodnutí", outcomeNames[data.outcome]]
  ]) {
    const row = element("div");
    row.append(element("dt", label), element("dd", value));
    list.append(row);
  }
  document.querySelector("#load-results").append(list);
  document.querySelector("#retention-results").replaceChildren(
    formatPartition("Před zatížením", data.idle),
    formatPartition("Při zatížení", data.loaded, data.loadedFootprints),
    formatPartition("Po skončení zatížení", data.released));
}

populate(positionSelect, display.positions.map(position => position.peakMeters), display.defaultPosition);
populate(toleranceSelect, display.tolerances, display.defaultTolerance);
positionSelect.addEventListener("change", update);
toleranceSelect.addEventListener("change", update);
showForce();
update();
</script>
</body>
</html>
)refinement"
