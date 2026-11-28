import type { Point, SphereWorldInfo } from "../../../contract/GameBridge";
import type { GlobeCellSample } from "../type/GlobeView";

const LatBins = 90;
const LonBins = 180;

// Continuous Köppen-Geiger climate belt classification from simulated annual temperature (°C) & precipitation (mm/yr).
function classifyClimateZone(tempC: number, precipMmYr: number, isOcean: boolean, hasOcean: boolean): string {
  if (!hasOcean) return "Hadean / Arid";
  if (isOcean) {
    if (tempC >= 20) return "Tropical sea";
    if (tempC >= 12) return "Subtropical sea";
    if (tempC >= 2) return "Temperate sea";
    return "Polar sea";
  }
  if (tempC < -8) return "EF Polar ice";
  if (tempC < -1) return "ET Tundra";
  const aridMm = Math.max(140, 220 + tempC * 16);
  if (precipMmYr < aridMm * 0.5) return tempC >= 16 ? "BWh Hot desert" : "BWk Cold desert";
  if (precipMmYr < aridMm) return tempC >= 16 ? "BSh Hot steppe" : "BSk Cold steppe";
  if (tempC >= 18) return precipMmYr >= 1650 ? "Af Tropical rain" : "Aw Tropical savanna";
  if (tempC >= 12.5 && precipMmYr < 950) return "Cs Subtropical";
  if (tempC >= 6) return "Cf Temperate";
  return "Df Boreal / Taiga";
}

function classifyBiome(
  r: number,
  g: number,
  b: number,
  elevation: number,
  seaLevel: number,
  hasOcean: boolean,
  isOcean: boolean,
  crustKm: number,
): string {
  const isMagma = !isOcean && r > 0.24 && r > g * 1.55 && r > b * 2.3;
  if (isOcean) return crustKm > 8 ? "Continental shelf / sub-sea basin" : "Ocean";
  if (isMagma) return r > 0.62 ? "Molten magma ocean" : "Active volcanic crust";
  if (!hasOcean) return "Primordial basalt crust";
  if (elevation < seaLevel - 2) return "Dry sub-sea basin / rift";
  if (r > 0.74 && g > 0.76 && b > 0.78) return "Snow & ice";
  if (elevation - seaLevel > 1400) return "Highlands & mountains";
  if (r > 0.56 && g > 0.46 && b < 0.44) return "Arid & desert";
  if (r > 0.36 && g > 0.38 && b > 0.32 && Math.abs(r - g) < 0.06) return "Tundra";
  if (g > r && g > b) return "Temperate land";
  return "Land";
}

// Spatial bucket table over the icosahedral globe mesh for O(1) hover elevation, biome & diagnostic lookup.
export function createGlobeLookup(sphere: SphereWorldInfo) {
  const { globe, radius, seaLevel } = sphere;
  const hasOcean = seaLevel > -50000;
  const count = globe.elevations.length;
  const hasDiag = globe.diagnostics && globe.diagnostics.length >= count * 4;
  const hasPlates = globe.tectonics && globe.tectonics.length >= count * 2;
  const hasOceanMask = globe.ocean && globe.ocean.length >= count;
  const buckets: number[][] = Array.from({ length: LatBins * LonBins }, () => []);

  const binOf = (ux: number, uy: number, uz: number) => {
    const lat = Math.asin(Math.max(-1, Math.min(1, uz)));
    const lon = Math.atan2(uy, ux);
    const j = Math.max(0, Math.min(LatBins - 1, Math.floor(((lat + Math.PI * 0.5) / Math.PI) * LatBins)));
    const i = Math.max(0, Math.min(LonBins - 1, Math.floor(((lon + Math.PI) / (2 * Math.PI)) * LonBins)));
    return [i, j] as const;
  };

  for (let v = 0; v < count; v++) {
    const [i, j] = binOf(globe.positions[v * 3], globe.positions[v * 3 + 1], globe.positions[v * 3 + 2]);
    buckets[j * LonBins + i].push(v);
  }

  return {
    sample([ux, uy, uz]: Point): GlobeCellSample {
      const [ci, cj] = binOf(ux, uy, uz);
      let best = 0;
      let bestDot = -2;
      const lonSpan = cj <= 4 || cj >= LatBins - 5 ? 6 : 1;
      for (let dj = -1; dj <= 1; dj++) {
        const j = Math.max(0, Math.min(LatBins - 1, cj + dj));
        for (let di = -lonSpan; di <= lonSpan; di++) {
          const i = (ci + di + LonBins) % LonBins;
          const list = buckets[j * LonBins + i];
          for (let k = 0; k < list.length; k++) {
            const v = list[k];
            const dot = globe.positions[v * 3] * ux + globe.positions[v * 3 + 1] * uy + globe.positions[v * 3 + 2] * uz;
            if (dot > bestDot) {
              bestDot = dot;
              best = v;
            }
          }
        }
      }
      if (bestDot < -1) {
        for (let v = 0; v < count; v++) {
          const dot = globe.positions[v * 3] * ux + globe.positions[v * 3 + 1] * uy + globe.positions[v * 3 + 2] * uz;
          if (dot > bestDot) {
            bestDot = dot;
            best = v;
          }
        }
      }
      const r = globe.colors[best * 3];
      const g = globe.colors[best * 3 + 1];
      const b = globe.colors[best * 3 + 2];
      const elevation = globe.elevations[best];
      const crustKm = (globe.crust ? globe.crust[best] : 0) / 1000;
      const isOcean = hasOcean && (hasOceanMask ? globe.ocean![best] > 0.5 : elevation <= seaLevel + 0.5);
      const isMagma = !isOcean && r > 0.24 && r > g * 1.55 && r > b * 2.3;
      const slope = hasDiag ? globe.diagnostics![best * 4 + 0] : 0;
      const tpiMeters = hasDiag ? globe.diagnostics![best * 4 + 1] : 0;
      const tempC = hasDiag ? globe.diagnostics![best * 4 + 2] : 15;
      const precipMmYr = (hasDiag ? globe.diagnostics![best * 4 + 3] : 0) * 1000;
      const plateDistKm = hasPlates ? (globe.tectonics![best * 2 + 0] * radius) / 1000 : 9999;
      const plateKind = hasPlates ? globe.tectonics![best * 2 + 1] : 0;
      return {
        elevation,
        isOcean,
        isMagma,
        biome: classifyBiome(r, g, b, elevation, seaLevel, hasOcean, isOcean, crustKm),
        slopeDeg: (Math.atan(Math.max(0, slope)) * 180) / Math.PI,
        tpiMeters,
        tempC,
        precipMmYr,
        climateZone: classifyClimateZone(tempC, precipMmYr, isOcean, hasOcean),
        crustKm,
        plateDistKm,
        plateKind,
      };
    },
  };
}

export type GlobeLookup = ReturnType<typeof createGlobeLookup>;
