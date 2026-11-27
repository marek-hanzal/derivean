import { select } from "../../dom/fn/select";

const Markup = `
  <canvas class="map-chart" aria-label="3D planet globe map"></canvas>
  <svg class="map-player" viewBox="-17 -17 34 34" aria-hidden="true"><circle r="14"/><path d="M0 -10.5 L7.5 9 L0 4.5 L-7.5 9 Z"/></svg>
  <header class="map-title map-panel"><i class="diamond"></i><span>GLOBE</span><strong data-map="world"></strong><span data-map="date"></span></header>
  <section class="map-readout map-panel" aria-live="off">
    <h2 data-map="subject"></h2>
    <dl data-map="readout"></dl>
  </section>
  <footer class="map-foot">
    <div class="map-meta map-panel" data-map="altitude"></div>
    <button type="button" class="map-centre" data-map="centre" hidden>Centre on player <kbd>C</kbd></button>
    <div class="map-keys map-panel">
      <span><kbd>M</kbd> Close</span>
      <span><kbd>DRAG</kbd> Rotate</span>
      <span><kbd>WHEEL</kbd> Zoom</span>
      <span><kbd>C</kbd> Centre</span>
      <span><kbd>SHIFT</kbd> + <kbd>CLICK</kbd> Teleport</span>
    </div>
  </footer>
`;

// Builds the 3D globe map's fixed chrome: the WebGPU canvas, player marker, title, readout, and controls.
export function buildMapChrome(root: HTMLElement) {
  root.innerHTML = Markup;
  const part = <T extends HTMLElement>(name: string) => select<T>(root, `[data-map="${name}"]`);
  return {
    canvas: select<HTMLCanvasElement>(root, ".map-chart"),
    player: select(root, ".map-player"),
    world: part("world"),
    date: part("date"),
    subject: part("subject"),
    readout: part("readout"),
    altitude: part("altitude"),
    centre: part<HTMLButtonElement>("centre"),
  };
}

export type MapChrome = ReturnType<typeof buildMapChrome>;
