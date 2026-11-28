// Cohesive interactive 3D planet globe map controller (~320 lines): owns orbital camera state,
// pointer drag/wheel/Shift+Click S² teleport input, hover telemetry readout and WebGPU globe surface lifecycle.
/// <reference types="@webgpu/types" />
import type { Frame, Point, WorldInfo } from "../../../contract/GameBridge";
import { readClock } from "../../calendar/fn/readClock";
import type { Pilot } from "../../control/type/Pilot";
import { worldName } from "../../hud/fn/worldName";
import { distance, metres } from "../../units/fn/length";
import { createGlobeLookup, type GlobeLookup } from "../fn/globeLookup";
import {
  clampView, DefaultDistance, formatLatLon, GlobeFovY, greatCircleKm, latLonFromUnit,
  MaxDistance, MinDistance, normalizePoint, projectToScreen, raySphereHit,
} from "../fn/globeMath";
import { waitingPilot } from "../fn/waitingPilot";
import type { Extent, GlobeView } from "../type/GlobeView";
import { buildMapChrome } from "../ui/MapChrome";
import { createGlobeSurface, type GlobeSurface } from "./GlobeSurface";

export interface MapHost {
  playing(): boolean;
  lock(): void | Promise<void>;
  device(): GPUDevice | undefined;
}

const ClickSlack = 6;
const TextMs = 90;
const ZoomPerWheelPixel = 0.0014;
const TanHalfFov = Math.tan(GlobeFovY * 0.5);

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

// Interactive 3D planet globe map: opened/closed with M, rotates smoothly across all latitudes & longitudes,
// zooms from full orbital view down to regional inspection, and Shift+Click teleports cleanly anywhere on S².
export function createWorldMap(root: HTMLElement, host: MapHost) {
  const chrome = buildMapChrome(root);
  let drawing: { device: GPUDevice; surface: GlobeSurface; loadedWorld?: WorldInfo } | undefined;
  let lookup: { world: WorldInfo; table: GlobeLookup } | undefined;
  const unusable = new WeakSet<GPUDevice>();

  let open = false;
  let following = true;
  let view: GlobeView = { lat: 0, lon: 0, distance: DefaultDistance };
  let extent: Extent = [1, 1];
  let latest: { world: WorldInfo; frame: Frame } | undefined;
  let cursor: [number, number] | undefined;
  let press: { x: number; y: number; moved: boolean; shift: boolean } | undefined;
  let travelSphere: Point | null = null;
  let texted = -Infinity;
  let escaping = false;

  const unlocked = () => document.dispatchEvent(new Event("pointerlockchange"));
  const capture = () => void Promise.resolve().then(() => host.lock()).catch(unlocked);

  function hide(resume: "now" | "released" | "never") {
    if (!open) return;
    open = false;
    root.hidden = true;
    press = undefined;
    cursor = undefined;
    delete root.dataset.dragging;
    escaping = resume === "released";
    if (resume === "now") capture();
    else if (resume === "never") unlocked();
  }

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
        hide("never");
      });
      if (world.sphere) surface.load(world.sphere);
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

  function show(span?: number) {
    if (!latest || !latest.world.sphere || !draws(latest.world)) return;
    open = true;
    escaping = false;
    following = true;
    root.hidden = false;
    extent = [root.clientWidth, root.clientHeight];
    centreOnPlayer(latest.frame);
    if (span !== undefined) {
      const radius = latest.world.sphere.radius;
      const desired = 1 + Math.max(0.05, Math.min(2.4, span / (radius * 2 * TanHalfFov)));
      view = clampView({ ...view, distance: desired });
    } else {
      view = clampView({ ...view, distance: DefaultDistance });
    }
    if (document.pointerLockElement) document.exitPointerLock();
  }

  function teleportToCursor(px: number, py: number) {
    const dir = raySphereHit(view, extent, px, py);
    if (!dir) return;
    travelSphere = dir;
    following = false;
  }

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
    chrome.date.textContent = readClock(frame.calendar);
    chrome.subject.textContent = hitDir ? "AT THE CURSOR" : "AT THE PLAYER";

    const rows: [string, string][] = [["Coordinates", formatLatLon(lat, lon)]];
    if (sample) {
      if (hasOcean) {
        const above = sample.elevation - sphere.seaLevel;
        rows.push(["Elevation", `${metres(sample.elevation)} m · ${distance(Math.abs(above))} ${above < 0 ? "below" : "above"} sea`]);
      } else {
        rows.push(["Elevation", `${metres(sample.elevation)} m`]);
      }
      rows.push(["Surface", sample.biome]);
    }
    if (hitDir) {
      const km = greatCircleKm(pDir, hitDir, sphere.radius);
      rows.push(["Distance", km >= 100 ? `${km.toFixed(0)} km` : `${km.toFixed(1)} km`]);
    } else {
      rows.push(["Mode", frame.flying ? "Flying" : "On foot"]);
    }

    chrome.readout.replaceChildren(...rows.flatMap(([name, value]) => {
      const term = document.createElement("dt");
      const detail = document.createElement("dd");
      term.textContent = name;
      detail.textContent = value;
      return [term, detail];
    }));

    const camAltKm = Math.max(0, (view.distance - 1) * sphere.radius) / 1000;
    chrome.altitude.textContent = `Orbit altitude ${camAltKm >= 100 ? `${Math.round(camAltKm).toLocaleString("en-US")} km` : `${camAltKm.toFixed(1)} km`}`;
    chrome.centre.hidden = following;
  }

  const local = (event: MouseEvent): [number, number] => {
    const box = chrome.canvas.getBoundingClientRect();
    return [event.clientX - box.left, event.clientY - box.top];
  };

  chrome.canvas.addEventListener("wheel", (event) => {
    if (!latest) return;
    event.preventDefault();
    // Exponential zoom relative to altitude above surface so both global and regional zoom feel smooth.
    const alt = Math.max(0.01, view.distance - 1);
    const nextAlt = alt * Math.exp(event.deltaY * ZoomPerWheelPixel);
    view = clampView({ ...view, distance: Math.max(MinDistance, Math.min(MaxDistance, 1 + nextAlt)) });
  }, { passive: false });

  chrome.canvas.addEventListener("pointerdown", (event) => {
    if (event.button !== 0) return;
    press = { x: event.clientX, y: event.clientY, moved: false, shift: event.shiftKey };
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
    press = { x: event.clientX, y: event.clientY, moved: true, shift: press.shift };
    following = false;
    root.dataset.dragging = "true";
  });

  for (const kind of ["pointerup", "pointercancel"] as const) {
    chrome.canvas.addEventListener(kind, (event) => {
      if (press && !press.moved && (press.shift || event.shiftKey) && kind === "pointerup") {
        teleportToCursor(...local(event));
      }
      press = undefined;
      delete root.dataset.dragging;
    });
  }

  chrome.canvas.addEventListener("pointerleave", () => { cursor = undefined; });
  chrome.centre.addEventListener("click", () => {
    following = true;
    if (latest) centreOnPlayer(latest.frame);
  });

  window.addEventListener("keydown", (event) => {
    if (event.repeat) return;
    if (!open) {
      if (event.code === "KeyM" && host.playing()) show();
    } else if (event.code === "KeyM" || event.code === "Escape") {
      event.preventDefault();
      hide(event.code === "Escape" ? "released" : "now");
    } else if (event.code === "KeyC") {
      following = true;
      if (latest) centreOnPlayer(latest.frame);
    }
  });
  window.addEventListener("keyup", (event) => {
    if (!escaping || event.code !== "Escape") return;
    escaping = false;
    capture();
  });
  window.addEventListener("blur", () => {
    if (!escaping) return;
    escaping = false;
    unlocked();
  });

  return {
    get open() { return open; },
    show,
    hide: () => hide("never"),
    paint(world: WorldInfo, frame: Frame, yaw: number, time: number) {
      latest = { world, frame };
      if (!open) return;
      const made = draws(world);
      if (!made || !world.sphere) return hide("never");
      extent = [root.clientWidth, root.clientHeight];
      if (extent[0] < 1 || extent[1] < 1) return;
      if (following) centreOnPlayer(frame);

      made.surface.draw(view, extent, sunInEcef(frame));

      const pDir = playerUnit(frame);
      const marker = projectToScreen(view, extent, pDir);
      chrome.player.style.visibility = marker.visible ? "visible" : "hidden";
      if (marker.visible) {
        let heading = -yaw;
        if (frame.sphere) {
          // Project local compass look vector (-south * cos(yaw) - east * sin(yaw)) onto screen for exact polar heading.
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

      if (time - texted >= TextMs) {
        texted = time;
        write(world, frame);
      }
    },
    steer: (pilot: Pilot) => waitingPilot(pilot, () => open || escaping, () => {
      const next = travelSphere;
      travelSphere = null;
      return next;
    }),
    settled: () => true,
    describe() {
      if (!open) return null;
      return {
        latDeg: Number(((view.lat * 180) / Math.PI).toFixed(2)),
        lonDeg: Number(((view.lon * 180) / Math.PI).toFixed(2)),
        distanceRadii: Number(view.distance.toFixed(3)),
        following,
      };
    },
  };
}
