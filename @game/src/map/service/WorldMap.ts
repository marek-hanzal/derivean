// Cohesive 3D planet globe base & map inspector (~643 lines): owns orbital camera state, pointer drag/zoom,
// single-click S² teleport, clean menu preview vs full 7-lens terrain/weather inspector, fixed-height telemetry
// readout, central geodesic scale bar, and WebGPU globe surface lifecycle. Mode transitions are owned by index.ts.
/// <reference types="@webgpu/types" />
import type { Frame, GlobalStormMarker, GlobalWeatherMap, Point, WorldInfo } from "../../../contract/GameBridge";
import { readZonedClock } from "../../calendar/fn/readClock";
import { zonedClockAt } from "../../calendar/fn/timeZone";
import { createClockControls } from "../../calendar/service/ClockPanel";
import type { WorldClock } from "../../calendar/service/WorldClock";
import type { Pilot } from "../../control/type/Pilot";
import { worldName } from "../../hud/fn/worldName";
import { distance, metres } from "../../units/fn/length";
import { GlobeLenses } from "../constant/lenses";
import { createGlobeLookup, type GlobeLookup } from "../fn/globeLookup";
import {
  cameraBasis, clampView, DefaultDistance, formatLatLon, GlobeFovY, greatCircleKm, latLonFromUnit,
  MaxDistance, MinDistance, normalizePoint, projectToScreen, raySphereHit, unitFromLatLon,
} from "../fn/globeMath";
import { waitingPilot } from "../fn/waitingPilot";
import type { Extent, GlobeInspectorState, GlobeLensId, GlobeView } from "../type/GlobeView";
import { buildMapChrome } from "../ui/MapChrome";
import { createGlobeSurface, type GlobeSurface } from "./GlobeSurface";

export type GlobeMode = "closed" | "menu" | "map";

export interface MapHost {
  clock: WorldClock;
  canEnter(): boolean;
  device(): GPUDevice | undefined;
  onTeleport(): void;
  onFailure(): void;
}

const ClickSlack = 6;
const TextMs = 90;
const ZoomPerWheelPixel = 0.0014;
const TanHalfFov = Math.tan(GlobeFovY * 0.5);
const ScaleStepsKm = [0.5, 1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000, 1500, 2000];
const MenuInspector: GlobeInspectorState = { lens: 0, showPlates: false, showGrid: false, flatLit: false };
const Compass8 = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"] as const;

function formatScaleTick(km: number): string {
  return km < 1 ? `${Math.round(km * 1000)} m` : `${km}`;
}

function formatScaleKm(km: number): string {
  if (km < 1) return `${Math.round(km * 1000)} m`;
  return km >= 1000 ? `${km.toLocaleString("en-US")} km` : `${km} km`;
}

function classifySlope(deg: number): string {
  if (deg >= 35) return "Cliff";
  if (deg >= 20) return "Mountain";
  if (deg >= 9) return "Hill";
  return "Plain";
}

function classifyTpi(tpi: number): string {
  if (tpi <= -220) return "Canyon";
  if (tpi <= -45) return "Valley";
  if (tpi >= 220) return "Peak";
  if (tpi >= 45) return "Ridge";
  return "Flat";
}

function classifyPlateKind(kind: number): string {
  if (kind <= -0.25) return "conv";
  if (kind >= 0.25) return "divg";
  return "trans";
}

function shortBiome(biome: string): string {
  if (biome.startsWith("Continental shelf")) return "Shelf / basin";
  if (biome === "Highlands & mountains") return "Highlands";
  if (biome === "Molten magma ocean") return "Magma ocean";
  if (biome === "Active volcanic crust") return "Volcanic";
  if (biome === "Primordial basalt crust") return "Basalt crust";
  if (biome === "Arid & desert") return "Desert";
  if (biome === "Temperate land") return "Temperate";
  return biome;
}

function sampleGlobalWeather(gw: GlobalWeatherMap, lat: number, lon: number) {
  const w = gw.width;
  const h = gw.height >> 1;
  if (w < 1 || h < 1 || gw.data.length < w * gw.height * 4) return undefined;
  const u = (((lon + Math.PI) / (2 * Math.PI)) % 1 + 1) % 1;
  const v = Math.max(0, Math.min(0.9999, (Math.PI * 0.5 - lat) / Math.PI));
  const i = Math.min(w - 1, Math.floor(u * w));
  const j = Math.min(h - 1, Math.floor(v * h));
  const top = (j * w + i) * 4;
  const bot = ((j + h) * w + i) * 4;
  const cloudPct = Math.round((gw.data[top + 0] / 255) * 100);
  const precipNorm = gw.data[top + 1] / 255;
  const precipMmH = precipNorm * precipNorm * 24;
  const presHpa = Math.round(930 + (gw.data[top + 2] / 255) * 120);
  const rhPct = Math.round((gw.data[top + 3] / 255) * 100);
  const windE = ((gw.data[bot + 0] / 255) - 0.5) * 130;
  const windN = ((gw.data[bot + 1] / 255) - 0.5) * 130;
  const speed = Math.hypot(windE, windN);
  const bearing = ((Math.atan2(windE, windN) * 180) / Math.PI + 360) % 360;
  const dir = Compass8[Math.round(bearing / 45) % 8];
  const system = (presHpa <= 980 || speed >= 33) ? "HURR"
    : (precipMmH >= 14 && speed >= 18) ? "STORM"
    : presHpa <= 998 ? "CYCL"
    : presHpa <= 1005 ? "L"
    : presHpa >= 1020 ? "H"
    : "M";
  return { cloudPct, precipMmH, presHpa, rhPct, speed, dir, system };
}

// Summarizes live local weather phenomena & potential (storms, tornados, rainbows, dust, fog) at any point on the globe.
function weatherOutlook(
  gw: GlobalWeatherMap,
  dir: Point,
  sunEcef: Point,
  radius: number,
  w: NonNullable<ReturnType<typeof sampleGlobalWeather>>,
  tempC: number,
  isOcean: boolean,
): string {
  const storms = gw.storms ?? [];
  let nearest: GlobalStormMarker | undefined;
  let nearestDistKm = 1e9;
  for (const s of storms) {
    const km = greatCircleKm(dir, s.center, radius);
    if (km < s.radiusOuterKm * 1.1 && km < nearestDistKm) {
      nearestDistKm = km;
      nearest = s;
    }
  }
  if (nearest) {
    if (nearest.kind === 1) {
      if (nearestDistKm < nearest.radiusMaxKm * 0.34) return "Calm Hurricane Eye";
      if (nearestDistKm < nearest.radiusMaxKm * 1.8) return "Hurricane Eyewall · lightning";
      return "Hurricane outer bands";
    }
    if (nearest.kind === 3 && nearestDistKm < nearest.radiusOuterKm * 0.92) {
      return "Supercell · Tornado & lightning";
    }
  }
  const sunElev = dir[0] * sunEcef[0] + dir[1] * sunEcef[1] + dir[2] * sunEcef[2];
  const aridLand = !isOcean && tempC > 2 && w.rhPct < 48 && w.precipMmH < 0.3;
  if (aridLand && w.speed >= 4.2) return w.speed >= 7.5 ? "Dust / Sandstorm (Haboob)" : "Blowing desert dust";
  if (w.precipMmH >= 0.25 && tempC <= 0.5) return w.speed >= 10 ? "Blizzard / Snow squall" : "Snowfall";
  if (w.precipMmH >= 5.5 && tempC > 2) return "Thunderstorm · lightning";
  if (w.precipMmH >= 0.2 && sunElev > 0.02 && sunElev < 0.78 && w.cloudPct < 82) {
    return "Sun shower · Rainbow likely";
  }
  if (w.precipMmH >= 1.8) return "Steady rain";
  if (w.precipMmH >= 0.2) return "Light showers";
  if (!isOcean && w.rhPct >= 84 && w.speed < 5.5 && sunElev < 0.28) return "Valley fog / mist likely";
  if (w.presHpa <= 1004 && w.cloudPct >= 62) return "Front · rain building";
  if (w.speed >= 12) return "Strong gale winds";
  if (w.cloudPct >= 75) return "Overcast";
  if (w.cloudPct >= 30) return "Partly cloudy";
  return "Clear & calm";
}

function sunInEcef(frame: Frame): Point {
  const s = frame.sphere;
  if (!s) return normalizePoint([0.6, 0.7, 0.35]);
  const [sx, sy, sz] = frame.sun;
  return normalizePoint([
    s.east[0] * sx + s.up[0] * sy + s.south[0] * sz,
    s.east[1] * sx + s.up[1] * sy + s.south[1] * sz,
    s.east[2] * sx + s.up[2] * sy + s.south[2] * sz,
  ]);
}

function playerUnit(frame: Frame): Point {
  if (frame.sphere) return normalizePoint(frame.sphere.ecefEye);
  return [1, 0, 0];
}

// Unified 3D planet globe base shared between the clean centered menu preview (`mode = "menu"`) and the full
// in-game M globe map (`mode = "map"`). Single-clicking any point on the planet teleports straight there and plays.
export function createWorldMap(root: HTMLElement, host: MapHost) {
  const chrome = buildMapChrome(root);
  const mapClock = createClockControls({
    dial: chrome.clockDial,
    date: chrome.clockDate,
    rates: chrome.clockRates,
    skips: chrome.clockSkips,
  }, host.clock);
  let drawing: { device: GPUDevice; surface: GlobeSurface; loadedWorld?: WorldInfo } | undefined;
  let lookup: { world: WorldInfo; table: GlobeLookup } | undefined;
  const unusable = new WeakSet<GPUDevice>();

  let mode: GlobeMode = "closed";
  let following = true;
  let lens: GlobeLensId = 0;
  let showPlates = false;
  let showScale = true;
  let showGrid = true;
  let flatLit = false;
  let view: GlobeView = { lat: 0, lon: 0, distance: DefaultDistance };
  let extent: Extent = [1, 1];
  let latest: { world: WorldInfo; frame: Frame } | undefined;
  let globalWeather: GlobalWeatherMap | undefined;
  let uploadedWeather: GlobalWeatherMap | undefined;
  let cursor: [number, number] | undefined;
  let press: { x: number; y: number; moved: boolean } | undefined;
  let travelSphere: Point | null = null;
  let texted = -Infinity;

  function draws(world: WorldInfo) {
    const device = host.device();
    if (drawing?.surface.usable && drawing.device === device) {
      if (drawing.loadedWorld !== world && world.sphere) {
        drawing.surface.load(world.sphere);
        drawing.loadedWorld = world;
      }
      return drawing;
    }
    drawing?.surface.dispose();
    drawing = undefined;
    if (!device || unusable.has(device)) return undefined;
    void device.lost.then(() => unusable.add(device));
    try {
      const surface = createGlobeSurface(chrome.canvas, device, (error) => {
        console.error("The globe map cannot be drawn", error);
        unusable.add(device);
        host.onFailure();
      });
      if (world.sphere) surface.load(world.sphere);
      uploadedWeather = undefined;
      drawing = { device, surface, loadedWorld: world.sphere ? world : undefined };
    } catch (error) {
      console.error("The globe map cannot be drawn", error);
    }
    return drawing;
  }

  function ensureLookup(world: WorldInfo): GlobeLookup | undefined {
    if (!world.sphere) return undefined;
    if (lookup?.world !== world) lookup = { world, table: createGlobeLookup(world.sphere) };
    return lookup.table;
  }

  function centreOnPlayer(frame: Frame) {
    const { lat, lon } = latLonFromUnit(playerUnit(frame));
    view = clampView({ ...view, lat, lon });
  }

  function setMode(next: GlobeMode, span?: number, world?: WorldInfo, frame?: Frame): boolean {
    if (world && frame) latest = { world, frame };
    if (next === "closed") {
      mode = "closed";
      root.hidden = true;
      delete root.dataset.mode;
      press = undefined;
      cursor = undefined;
      delete root.dataset.dragging;
      return true;
    }
    if (!latest || !latest.world.sphere || !draws(latest.world)) return false;
    const wasClosed = mode === "closed";
    mode = next;
    root.dataset.mode = next;
    root.hidden = false;
    press = undefined;
    delete root.dataset.dragging;
    extent = [chrome.viewport.clientWidth, chrome.viewport.clientHeight];
    if (wasClosed || span !== undefined) {
      following = true;
      centreOnPlayer(latest.frame);
      if (span !== undefined) {
        const radius = latest.world.sphere.radius;
        const desired = 1 + Math.max(0.05, Math.min(2.4, span / (radius * 2 * TanHalfFov)));
        view = clampView({ ...view, distance: desired });
      } else {
        view = clampView({ ...view, distance: next === "menu" ? 2.65 : DefaultDistance });
      }
    }
    return true;
  }

  function teleportToCursor(px: number, py: number): boolean {
    const dir = raySphereHit(view, extent, px, py);
    if (!dir) return false;
    travelSphere = dir;
    following = false;
    return true;
  }

  // Fixed 9-row readout prevents layout shifts or UI jumps when values update under the cursor.
  function write(world: WorldInfo, frame: Frame) {
    const sphere = world.sphere;
    if (!sphere) return;
    const table = ensureLookup(world);
    const pDir = playerUnit(frame);
    const hitDir = cursor ? raySphereHit(view, extent, cursor[0], cursor[1]) : null;
    const dir = hitDir ?? pDir;
    const { lat, lon } = latLonFromUnit(dir);
    const sample = table?.sample(dir);
    const hasOcean = sphere.seaLevel > -50000;

    chrome.world.textContent = worldName(world);
    chrome.date.textContent = readZonedClock(frame);
    chrome.subject.textContent = hitDir ? "AT CURSOR · CLICK TO TELEPORT" : "AT PLAYER";
    const pointClock = zonedClockAt(frame, lon);

    let elevTxt = "—";
    let slopeTxt = "—";
    let tpiTxt = "—";
    let climTxt = "—";
    let crustTxt = "—";
    let skyTxt = "—";
    let windTxt = "—";
    let outlookTxt = "—";
    let surfTxt = "—";
    if (sample) {
      if (hasOcean) {
        const above = sample.elevation - sphere.seaLevel;
        const tag = above < 0 && sample.crustKm > 8 ? " basin" : "";
        elevTxt = `${above >= 0 ? "+" : "-"}${distance(Math.abs(above))}${tag}`;
      } else {
        elevTxt = `${metres(sample.elevation)} m`;
      }
      slopeTxt = `${sample.slopeDeg.toFixed(1)}° · ${classifySlope(sample.slopeDeg)}`;
      const tpiSign = sample.tpiMeters >= 0 ? "+" : "";
      tpiTxt = `${tpiSign}${Math.round(sample.tpiMeters)} m · ${classifyTpi(sample.tpiMeters)}`;
      climTxt = hasOcean ? `${sample.climateZone} · ${sample.tempC.toFixed(0)}°C · ${Math.round(sample.precipMmYr)} mm` : "—";
      const plateNote = sample.plateDistKm < 650
        ? `${Math.round(sample.plateDistKm)} km ${classifyPlateKind(sample.plateKind)}`
        : "interior";
      crustTxt = `${sample.crustKm.toFixed(1)} km · ${plateNote}`;
      if (hasOcean && globalWeather) {
        const w = sampleGlobalWeather(globalWeather, lat, lon);
        if (w) {
          skyTxt = `${w.presHpa} hPa (${w.system}) · ${w.cloudPct}%`;
          windTxt = `${Math.round(w.speed)} m/s ${w.dir} · ${w.precipMmH >= 0.15 ? `${w.precipMmH.toFixed(1)} mm/h` : `${w.rhPct}% RH`}`;
          outlookTxt = weatherOutlook(globalWeather, dir, sunInEcef(frame), sphere.radius, w, sample.tempC, sample.isOcean);
        }
      }
      surfTxt = shortBiome(sample.biome);
    }
    const distTxt = hitDir
      ? (() => {
        const km = greatCircleKm(pDir, hitDir, sphere.radius);
        return km >= 100 ? `${km.toFixed(0)} km` : `${km.toFixed(1)} km`;
      })()
      : (frame.flying ? "Flying" : "On foot");

    const rows: readonly [string, string][] = [
      ["Coords", formatLatLon(lat, lon)],
      ["Local Time", `${pointClock.localShortDateText} · ${pointClock.localText} ${pointClock.zone}`],
      ["Elevation", elevTxt],
      ["Slope", slopeTxt],
      ["Relief", tpiTxt],
      ["Climate", climTxt],
      ["Crust", crustTxt],
      ["Live Sky", skyTxt],
      ["Wind", windTxt],
      ["Outlook", outlookTxt],
      ["Surface", surfTxt],
      [hitDir ? "Distance" : "Mode", distTxt],
    ];

    chrome.readout.replaceChildren(...rows.flatMap(([name, value]) => {
      const term = document.createElement("dt");
      const detail = document.createElement("dd");
      term.textContent = name;
      detail.textContent = value;
      return [term, detail];
    }));

    const camAltKm = Math.max(0, (view.distance - 1) * sphere.radius) / 1000;
    chrome.altitude.textContent = `Orbit ${camAltKm >= 100 ? `${Math.round(camAltKm).toLocaleString("en-US")} km` : `${camAltKm.toFixed(1)} km`}`;
    chrome.centre.hidden = following;
  }

  const local = (event: MouseEvent): [number, number] => {
    const box = chrome.canvas.getBoundingClientRect();
    return [event.clientX - box.left, event.clientY - box.top];
  };

  chrome.canvas.addEventListener("wheel", (event) => {
    if (!latest || mode === "closed") return;
    event.preventDefault();
    const alt = Math.max(0.01, view.distance - 1);
    const nextAlt = alt * Math.exp(event.deltaY * ZoomPerWheelPixel);
    view = clampView({ ...view, distance: Math.max(MinDistance, Math.min(MaxDistance, 1 + nextAlt)) });
  }, { passive: false });

  chrome.canvas.addEventListener("pointerdown", (event) => {
    if (event.button !== 0 || mode === "closed") return;
    press = { x: event.clientX, y: event.clientY, moved: false };
    chrome.canvas.setPointerCapture(event.pointerId);
  });

  chrome.canvas.addEventListener("pointermove", (event) => {
    cursor = local(event);
    if (!press) return;
    if (!press.moved && Math.hypot(event.clientX - press.x, event.clientY - press.y) < ClickSlack) return;
    const dx = event.clientX - press.x;
    const dy = event.clientY - press.y;
    const radPerPx = (2 * Math.max(0.08, view.distance - 0.92) * TanHalfFov) / Math.max(1, extent[1]);
    view = clampView({
      ...view,
      lon: view.lon - dx * radPerPx,
      lat: view.lat + dy * radPerPx,
    });
    press = { x: event.clientX, y: event.clientY, moved: true };
    following = false;
    root.dataset.dragging = "true";
  });

  for (const kind of ["pointerup", "pointercancel"] as const) {
    chrome.canvas.addEventListener(kind, (event) => {
      if (press && !press.moved && kind === "pointerup" && mode !== "closed") {
        // Single click anywhere on the planet (in menu OR in-game map) teleports there and enters play immediately!
        if (host.canEnter() && teleportToCursor(...local(event))) host.onTeleport();
      }
      press = undefined;
      delete root.dataset.dragging;
    });
  }

  function syncInspectorUi() {
    const spec = GlobeLenses[lens];
    chrome.lensName.textContent = spec.label;
    chrome.legendBar.style.background = spec.gradient;
    chrome.legendTicks[0].textContent = spec.ticks[0];
    chrome.legendTicks[1].textContent = spec.ticks[1];
    chrome.legendTicks[2].textContent = spec.ticks[2];
    chrome.legendHint.textContent = spec.hint;
    for (const btn of chrome.lensButtons) {
      btn.setAttribute("aria-pressed", Number(btn.dataset.lens) === lens ? "true" : "false");
    }
    const states: Record<string, boolean> = {
      plates: showPlates,
      scale: showScale,
      grid: showGrid,
      unlit: flatLit,
    };
    for (const btn of chrome.toggleButtons) {
      const key = btn.dataset.toggle ?? "";
      btn.setAttribute("aria-pressed", states[key] ? "true" : "false");
    }
  }
  syncInspectorUi();

  function setLens(next: GlobeLensId) {
    lens = next;
    syncInspectorUi();
  }

  for (const btn of chrome.lensButtons) {
    btn.addEventListener("click", () => {
      const id = Number(btn.dataset.lens);
      if (id >= 0 && id <= 6) setLens(id as GlobeLensId);
    });
  }

  for (const btn of chrome.toggleButtons) {
    btn.addEventListener("click", () => {
      switch (btn.dataset.toggle) {
        case "plates": showPlates = !showPlates; break;
        case "scale": showScale = !showScale; break;
        case "grid": showGrid = !showGrid; break;
        case "unlit": flatLit = !flatLit; break;
      }
      syncInspectorUi();
    });
  }

  chrome.canvas.addEventListener("pointerleave", () => { cursor = undefined; });
  chrome.centre.addEventListener("click", () => {
    following = true;
    if (latest) centreOnPlayer(latest.frame);
  });

  // Only handle map-internal inspector/camera hotkeys; Esc and M transitions are owned centrally by index.ts.
  window.addEventListener("keydown", (event) => {
    if (event.repeat || mode !== "map") return;
    const tag = document.activeElement?.tagName;
    if (tag === "INPUT" || tag === "TEXTAREA") return;
    if (event.code === "KeyC") {
      following = true;
      if (latest) centreOnPlayer(latest.frame);
    } else if (event.code === "KeyT") {
      showPlates = !showPlates;
      syncInspectorUi();
    } else if (event.code === "KeyR") {
      showScale = !showScale;
      syncInspectorUi();
    } else if (event.code === "KeyG") {
      showGrid = !showGrid;
      syncInspectorUi();
    } else if (event.code === "KeyF") {
      flatLit = !flatLit;
      syncInspectorUi();
    } else if (event.code >= "Digit1" && event.code <= "Digit7") {
      setLens((Number(event.code.slice(5)) - 1) as GlobeLensId);
    }
  });

  return {
    get open() { return mode !== "closed"; },
    get mode() { return mode; },
    setMode,
    paint(world: WorldInfo, frame: Frame, yaw: number, time: number) {
      latest = { world, frame };
      if (frame.globalWeather) globalWeather = frame.globalWeather;
      if (mode === "closed") return;
      const made = draws(world);
      if (!made || !world.sphere) return host.onFailure();
      if (globalWeather && uploadedWeather !== globalWeather) {
        made.surface.updateWeather(globalWeather);
        uploadedWeather = globalWeather;
      }
      extent = [chrome.viewport.clientWidth, chrome.viewport.clientHeight];
      if (extent[0] < 1 || extent[1] < 1) return;
      if (following) centreOnPlayer(frame);

      const drawState = mode === "menu" ? MenuInspector : { lens, showPlates, showGrid, flatLit };
      made.surface.draw(view, extent, sunInEcef(frame), frame.celestial, drawState);

      const wantScale = mode === "map" && showScale;
      chrome.scale.hidden = !wantScale;
      if (wantScale) {
        const radiusKm = world.sphere.radius / 1000;
        const centerDir = unitFromLatLon(view.lat, view.lon);
        const { right } = cameraBasis(view);
        const cx = extent[0] * 0.5;
        const maxBarPx = Math.min(340, extent[0] * 0.34);
        const minBarPx = Math.min(140, maxBarPx * 0.5);
        let chosenKm = ScaleStepsKm[0];
        let barPx = 0;
        for (const stepKm of ScaleStepsKm) {
          const halfAng = (1.5 * stepKm) / radiusKm;
          if (halfAng > 0.52) break;
          const p: Point = [
            centerDir[0] * Math.cos(halfAng) + right[0] * Math.sin(halfAng),
            centerDir[1] * Math.cos(halfAng) + right[1] * Math.sin(halfAng),
            centerDir[2] * Math.cos(halfAng) + right[2] * Math.sin(halfAng),
          ];
          const proj = projectToScreen(view, extent, p);
          if (!proj.visible) break;
          const widthPx = Math.abs(proj.x - cx) * 2;
          if (barPx > 0 && widthPx > maxBarPx) break;
          chosenKm = stepKm;
          barPx = widthPx;
          if (widthPx >= minBarPx) break;
        }
        if (barPx <= 0) {
          chrome.scale.hidden = true;
        } else {
          chrome.scaleBar.style.width = `${barPx.toFixed(1)}px`;
          chrome.ticks[0].textContent = "0";
          chrome.ticks[1].textContent = formatScaleTick(chosenKm);
          chrome.ticks[2].textContent = formatScaleTick(chosenKm * 2);
          chrome.ticks[3].textContent = formatScaleKm(chosenKm * 3);
        }
      }

      const pDir = playerUnit(frame);
      const marker = projectToScreen(view, extent, pDir);
      chrome.player.style.visibility = marker.visible ? "visible" : "hidden";
      if (marker.visible) {
        let heading = -yaw;
        if (frame.sphere) {
          const { east, south } = frame.sphere;
          const cy = Math.cos(yaw), sy = Math.sin(yaw);
          const ahead = normalizePoint([
            pDir[0] + (-south[0] * cy - east[0] * sy) * 0.02,
            pDir[1] + (-south[1] * cy - east[1] * sy) * 0.02,
            pDir[2] + (-south[2] * cy - east[2] * sy) * 0.02,
          ]);
          const tip = projectToScreen(view, extent, ahead);
          if (Math.hypot(tip.x - marker.x, tip.y - marker.y) > 0.25) {
            heading = Math.atan2(tip.x - marker.x, -(tip.y - marker.y));
          }
        }
        chrome.player.style.transform = `translate(${marker.x.toFixed(1)}px, ${marker.y.toFixed(1)}px) rotate(${heading.toFixed(3)}rad)`;
      }

      // Project live Hurricane / Supercell Tornado / Storm pins directly onto the globe in Weather/Radar lens!
      const stormPins = chrome.storms;
      const showStorms = mode === "map" && lens === 6 && globalWeather?.storms && globalWeather.storms.length > 0;
      if (!showStorms) {
        if (stormPins.childElementCount > 0) stormPins.replaceChildren();
      } else {
        const active = globalWeather!.storms!.filter((s) => s.kind !== 2 || s.intensity >= 0.42);
        while (stormPins.childElementCount < active.length) {
          const el = document.createElement("span");
          el.className = "map-storm-pin";
          stormPins.appendChild(el);
        }
        while (stormPins.childElementCount > active.length) {
          stormPins.lastElementChild?.remove();
        }
        for (let i = 0; i < active.length; i++) {
          const s = active[i];
          const el = stormPins.children[i] as HTMLElement;
          const proj = projectToScreen(view, extent, s.center);
          if (!proj.visible) {
            el.style.visibility = "hidden";
            continue;
          }
          el.style.visibility = "visible";
          el.dataset.kind = String(s.kind);
          el.textContent = s.kind === 1
            ? `HURR · ${Math.round(s.maxWind)} m/s`
            : s.kind === 3
              ? "TORNADO"
              : "STORM";
          el.style.transform = `translate(${proj.x.toFixed(1)}px, ${proj.y.toFixed(1)}px) translate(-50%, -50%)`;
        }
      }

      if (mode === "map") {
        mapClock.paint(frame);
        if (time - texted >= TextMs) {
          texted = time;
          write(world, frame);
        }
      }
    },
    steer: (pilot: Pilot) => waitingPilot(pilot, () => mode === "map" || travelSphere !== null, () => {
      const next = travelSphere;
      travelSphere = null;
      return next;
    }),
    settled: () => true,
    describe() {
      if (mode === "closed") return null;
      return {
        mode,
        latDeg: Number(((view.lat * 180) / Math.PI).toFixed(2)),
        lonDeg: Number(((view.lon * 180) / Math.PI).toFixed(2)),
        distanceRadii: Number(view.distance.toFixed(3)),
        following,
        lens,
        showPlates,
        showGrid,
        flatLit,
      };
    },
  };
}
