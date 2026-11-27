import type { Frame, WorldInfo } from "../../../contract/GameBridge";
import type { Pilot } from "../../control/type/Pilot";
import { select } from "../../dom/fn/select";
import { formatAge } from "../../units/fn/age";

function text(element: HTMLElement, value: string) {
  if (element.textContent !== value) element.textContent = value;
}
function data(element: HTMLElement, key: string, value: string) {
  if (element.dataset[key] !== value) element.dataset[key] = value;
}

export function createGameHud(hud: HTMLElement) {
  const crosshair = select(hud, ".crosshair");
  const worldTag = select(hud, "#world-tag");
  const materialName = select(hud, "#material");
  let baseTag = "";

  return {
    world(world: WorldInfo) {
      baseTag = `Seed ${world.seed} · ${formatAge(world.age)}`;
      worldTag.textContent = baseTag;
    },
    paint(world: WorldInfo, frame: Frame, _pilot: Pilot) {
      if (frame.sphere) {
        const lat = frame.sphere.latitude * 180 / Math.PI;
        const lon = frame.sphere.longitude * 180 / Math.PI;
        const hasSea = frame.sphere.seaLevel > -50000;
        const alt = hasSea ? frame.sphere.altitude - frame.sphere.seaLevel : frame.sphere.altitude - (frame.ground ?? frame.sphere.altitude);
        const latS = `${Math.abs(lat).toFixed(2)}°${lat >= 0 ? "N" : "S"}`;
        const lonS = `${Math.abs(lon).toFixed(2)}°${lon >= 0 ? "E" : "W"}`;
        const altS = Math.abs(alt) >= 1000 ? `${(alt / 1000).toFixed(1)} km` : `${Math.round(alt)} m`;
        const mode = frame.flying ? "Fly" : "Walk";
        text(worldTag, `${baseTag} · ${latS} ${lonS} · ${altS} · ${mode}`);
      }
      const material = frame.target ? world.materials[frame.target.material] : undefined;
      const tempC = `${Math.round(frame.weather.temperature)}°C`;
      data(hud, "flying", String(frame.flying));
      data(crosshair, "target", String(frame.target !== null));
      text(materialName, material ? `${material.name} · ${material.density} kg/m³ · ${tempC}` : tempC);
    },
  };
}
