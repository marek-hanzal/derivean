import { select } from "../../dom/fn/select";
import { GlobeLenses } from "../constant/lenses";

const LensButtonsMarkup = GlobeLenses.map((lens) => (
  `<button type="button" class="map-chip" data-lens="${lens.id}" aria-pressed="${lens.id === 0 ? "true" : "false"}"><kbd>${lens.key}</kbd><span>${lens.label}</span></button>`
)).join("");

const Markup = `
  <div class="map-viewport" data-map="viewport">
    <canvas class="map-chart" aria-label="3D planet globe map"></canvas>
    <div class="map-storms map-only" data-map="storms" aria-hidden="true"></div>
    <svg class="map-player" viewBox="-17 -17 34 34" aria-hidden="true"><circle r="14"/><path d="M0 -10.5 L7.5 9 L0 4.5 L-7.5 9 Z"/></svg>
    <div class="map-scale map-only" data-map="scale" aria-hidden="true">
      <div class="map-scale-bar" data-map="scaleBar">
        <span class="map-scale-seg"></span>
        <span class="map-scale-seg"></span>
        <span class="map-scale-seg"></span>
      </div>
      <div class="map-scale-ticks">
        <span data-map="tick0">0</span>
        <span data-map="tick1"></span>
        <span data-map="tick2"></span>
        <span data-map="tick3"></span>
      </div>
    </div>
  </div>
  <header class="map-title map-panel map-only"><i class="diamond"></i><span>GLOBE</span><strong data-map="world"></strong><span data-map="date"></span></header>
  <aside class="map-right map-only">
    <section class="map-readout map-panel" aria-live="off">
      <h2 data-map="subject"></h2>
      <dl data-map="readout"></dl>
    </section>
    <section class="map-inspector map-panel" aria-label="Terrain inspector">
      <div class="map-inspector-head">
        <h2>INSPECTOR</h2>
        <span data-map="lensName">Natural</span>
      </div>
      <div class="map-lens-grid">${LensButtonsMarkup}</div>
      <div class="map-legend">
        <div class="map-legend-bar" data-map="legendBar"></div>
        <div class="map-legend-ticks">
          <span data-map="leg0"></span>
          <span data-map="leg1"></span>
          <span data-map="leg2"></span>
        </div>
        <div class="map-legend-hint" data-map="legendHint"></div>
      </div>
      <div class="map-toggle-row">
        <button type="button" class="map-chip map-toggle" data-toggle="plates" aria-pressed="false"><kbd>T</kbd><span>Plates</span></button>
        <button type="button" class="map-chip map-toggle" data-toggle="scale" aria-pressed="true"><kbd>R</kbd><span>Scale</span></button>
        <button type="button" class="map-chip map-toggle" data-toggle="grid" aria-pressed="true"><kbd>G</kbd><span>Grid</span></button>
        <button type="button" class="map-chip map-toggle" data-toggle="unlit" aria-pressed="false"><kbd>F</kbd><span>Unlit</span></button>
      </div>
    </section>
    <section class="map-clock map-panel" aria-label="Local time">
      <div class="map-clock-head">
        <h2>LOCAL TIME</h2>
        <span data-map="clockDate"></span>
      </div>
      <div class="clock-dial-wrap">
        <div class="clock-dial" data-map="clockDial" role="slider" aria-label="Local solar hour" aria-valuemin="0" aria-valuemax="23" tabindex="0"></div>
        <div class="clock-controls">
          <div class="choices" data-map="clockRates" role="group" aria-label="Clock rate"></div>
          <div class="choices" data-map="clockSkips" role="group" aria-label="Skip ahead"></div>
        </div>
      </div>
    </section>
  </aside>
  <div class="map-menu-hint menu-only">Click planet to land · Drag to rotate · Scroll to zoom</div>
  <footer class="map-foot map-only">
    <div class="map-meta map-panel" data-map="altitude"></div>
    <button type="button" class="map-centre" data-map="centre" hidden>Centre <kbd>C</kbd></button>
    <div class="map-keys map-panel">
      <span><kbd>CLICK</kbd> Teleport</span>
      <span><kbd>DRAG</kbd> Rotate</span>
      <span><kbd>WHEEL</kbd> Zoom</span>
      <span><kbd>1-7</kbd> Lenses</span>
      <span><kbd>F</kbd> Unlit</span>
      <span><kbd>M</kbd> / <kbd>ESC</kbd> Back</span>
    </div>
  </footer>
`;

// Builds the 3D globe base chrome: full-viewport centered WebGPU canvas & player marker (shared between the
// clean menu preview and the full in-game M globe map with telemetry readout, 7-lens inspector, and scale bar).
export function buildMapChrome(root: HTMLElement) {
  root.innerHTML = Markup;
  const part = <T extends HTMLElement>(name: string) => select<T>(root, `[data-map="${name}"]`);
  return {
    viewport: part("viewport"),
    canvas: select<HTMLCanvasElement>(root, ".map-chart"),
    storms: part("storms"),
    player: select(root, ".map-player"),
    world: part("world"),
    date: part("date"),
    subject: part("subject"),
    readout: part("readout"),
    altitude: part("altitude"),
    centre: part<HTMLButtonElement>("centre"),
    scale: part("scale"),
    scaleBar: part("scaleBar"),
    ticks: [part("tick0"), part("tick1"), part("tick2"), part("tick3")] as const,
    lensName: part("lensName"),
    legendBar: part("legendBar"),
    legendTicks: [part("leg0"), part("leg1"), part("leg2")] as const,
    legendHint: part("legendHint"),
    lensButtons: Array.from(root.querySelectorAll<HTMLButtonElement>("[data-lens]")),
    toggleButtons: Array.from(root.querySelectorAll<HTMLButtonElement>("[data-toggle]")),
    clockDial: part("clockDial"),
    clockDate: part("clockDate"),
    clockRates: part("clockRates"),
    clockSkips: part("clockSkips"),
  };
}

export type MapChrome = ReturnType<typeof buildMapChrome>;
