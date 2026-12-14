R"CUTS(<!doctype html>
<html lang="cs">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Řezy hmotou · DeRivean</title>
<style>
:root {
  color-scheme: dark;
  font-family: system-ui, sans-serif;
  color: #eef4f7;
  background: #111a20;
  --muted: #abc0ca;
  --border: #344a55;
  --thin: #eab96d;
  --matter: #6699a8;
  --upper: #80ae91;
  --empty: #22343e;
  --reference: #ffd18c;
}
* { box-sizing: border-box; }
[hidden] { display: none !important; }
body { margin: 0; }
main { width: min(1110px, 100%); margin: auto; padding: 32px clamp(14px, 4vw, 46px); }
h1 { margin: 0 0 8px; font-size: clamp(1.7rem, 5vw, 2.6rem); letter-spacing: -.035em; }
h2 { margin: 0 0 8px; font-size: 1.05rem; }
p { margin: 0 0 12px; line-height: 1.5; }
.controls, .charts { display: grid; gap: 12px; }
.controls { grid-template-columns: minmax(13rem, 1fr) minmax(15rem, 2fr); margin: 24px 0 12px; }
.control, .chart { border: 1px solid var(--border); border-radius: 12px; background: #19262e; padding: 14px; }
.control label { display: block; font-weight: 650; margin-bottom: 5px; }
.depth-label { display: flex; justify-content: space-between; gap: 12px; }
select { width: 100%; padding: 6px; border: 1px solid var(--border); border-radius: 5px; background: #22343e; font: inherit; }
input[type="range"] { display: block; width: 100%; margin: 5px 0; accent-color: var(--thin); }
output, .plane, .measurement, .revisions { font-variant-numeric: tabular-nums; }
output { color: var(--thin); white-space: nowrap; }
.plane, .revisions, .intro, .note, .legend { color: var(--muted); }
.plane { margin: 16px 0 6px; font-weight: 650; }
.legend { list-style: none; padding: 0; margin: 16px 0; display: flex; flex-wrap: wrap; gap: 8px 18px; }
.legend li { display: flex; align-items: center; gap: 7px; }
.swatch { display: inline-block; flex: 0 0 20px; height: 12px; border-radius: 2px; border: 1px solid #879ba3; }
.matter-key { background: var(--matter); }
.thin-key { background: var(--thin); }
.upper-key { background: var(--upper); }
.empty-key { background: var(--empty); }
.unknown-key { background: repeating-linear-gradient(135deg, #151e25 0 3px, #4b626e 3px 4px); }
.reference-key { height: 0; border: 0; border-top: 2px dashed var(--reference); }
.charts { grid-template-columns: repeat(2, minmax(0, 1fr)); }
.charts.single { grid-template-columns: minmax(0, 43rem); }
.chart svg { display: block; width: 100%; height: auto; }
.chart svg text { fill: #b6c8cf; stroke: none; }
.frame { fill: url(#unavailable); }
.hatch { stroke: #4b626e; stroke-width: 1; vector-effect: non-scaling-stroke; }
.known { fill: var(--empty); }
.matter { fill: var(--matter); }
.thin { fill: var(--thin); }
.upper { fill: var(--upper); }
.index-boundary, .grid-line, .crop-edge, .reference { fill: none; vector-effect: non-scaling-stroke; }
.grid-line { stroke: #a9c2cc; stroke-opacity: .22; }
.crop-edge { stroke: #7d969f; }
.index-boundary { stroke: #dfedf2; stroke-dasharray: 4 5; stroke-opacity: .75; }
.reference { stroke: var(--reference); stroke-dasharray: 5 4; stroke-width: 1.5; }
.measurement { margin: 8px 0 0; }
.revisions { overflow-wrap: anywhere; margin-top: 16px; }
.measurement, .revisions, .note { font-size: .9rem; }
fieldset { display: flex; gap: 6px 12px; flex-wrap: wrap; margin: 0 0 10px; padding: 6px 10px 8px; border: 1px solid var(--border); border-radius: 6px; }
.browser-definitions { position: absolute; width: 0; height: 0; }
@media (max-width: 650px) {
  .controls, .charts { grid-template-columns: 1fr; }
  .legend { gap: 7px 12px; }
}
</style>
</head>
<body>
<main>
<h1>Řezy hmotou</h1>
<p class="intro">Kontrolní tělesa DeRiveanu. Změnou polohy vybereš jeden z řezů změřených přímo nad neměnným snímkem.</p>
<noscript><p>Výběr uloženého řezu vyžaduje JavaScript v prohlížeči.</p></noscript>
<svg class="browser-definitions" aria-hidden="true"><defs>
  <pattern id="unavailable" width="0.0375" height="0.0375" patternUnits="userSpaceOnUse" patternTransform="rotate(40)">
    <rect width="0.0375" height="0.0375" fill="#151e25"/><path class="hatch" d="M0 0 V0.0375"/>
  </pattern>
</defs></svg>
<div class="controls">
  <div class="control">
    <label for="fixture">Kontrolní těleso</label>
    <select id="fixture">
      <option value="inclined">Šikmá vrstva · S01</option>
      <option value="gap">Oddělené vrstvy · S01</option>
      <option value="sphere">Koule · poloměr 1 m</option>
    </select>
  </div>
  <div class="control">
    <div class="depth-label"><label for="position">Posun roviny</label><output id="offset" for="position"></output></div>
    <input id="position" type="range" min="0" step="1" aria-describedby="plane spacing">
    <small id="spacing" class="note"></small>
  </div>
</div>
<p id="plane" class="plane"></p>
<p id="description" class="note"></p>
<ul class="legend" aria-label="Legenda">
  <li><i class="swatch matter-key" aria-hidden="true"></i><span id="matter-label">Hmota</span></li>
  <li id="thin-legend"><i class="swatch thin-key" aria-hidden="true"></i>Vrstva 5 cm ve směru Z</li>
  <li id="upper-legend" hidden><i class="swatch upper-key" aria-hidden="true"></i>Horní vrstva</li>
  <li><i class="swatch empty-key" aria-hidden="true"></i>Známé prázdno v řezu</li>
  <li><i class="swatch unknown-key" aria-hidden="true"></i>Mimo rozsah exportu</li>
  <li id="reference-legend" hidden><i class="swatch reference-key" aria-hidden="true"></i>Analytický obrys</li>
</ul>
<div id="charts" class="charts single">
  <section class="chart" aria-labelledby="section-heading">
    <h2 id="section-heading">Řez uloženou geometrií</h2>
    <div id="section-plot"></div>
    <div id="section-measurements" class="measurement"></div>
  </section>
  <section id="sampling" class="chart" aria-labelledby="sampling-heading" hidden>
    <h2 id="sampling-heading">Bodové čtení stejného řezu</h2>
    <fieldset id="density">
      <legend>Hustota vzorků</legend>
      <label><input type="radio" name="density" value="sparse" checked> 8 × 8</label>
      <label><input type="radio" name="density" value="dense"> 24 × 24</label>
    </fieldset>
    <div id="sample-plot"></div>
    <div id="sample-measurements" class="measurement"></div>
  </section>
</div>
<p id="snapshot" class="revisions"></p>
<p class="note">Šrafování značí místa, pro která export řez neobsahuje. Barevné výplně zobrazují obsazenou plochu. Osová čísla jsou v metrech.</p>
)CUTS"
