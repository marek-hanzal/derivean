import type { Point, SphereWorldInfo } from "../../../contract/GameBridge";
import type { GlobeCellSample } from "../type/GlobeView";

const LatBins = 90;
const LonBins = 180;

function classifyBiome(r: number, g: number, b: number, elevation: number, seaLevel: number, hasOcean: boolean): GlobeCellSample {
  const isMagma = r > 0.35 && r > g * 1.6 && r > b * 2.4;
  const isOcean = hasOcean && !isMagma && elevation <= seaLevel + 0.5;
  let biome = "Land";
  if (isMagma) biome = r > 0.65 ? "Molten magma ocean" : "Active volcanic crust";
  else if (!hasOcean) biome = "Primordial basalt crust";
  else if (isOcean) biome = "Ocean";
  else if (r > 0.8 && g > 0.8 && b > 0.85) biome = "Snow & ice";
  else if (elevation - seaLevel > 1400) biome = "Highlands & mountains";
  else if (r > 0.58 && g > 0.48 && b < 0.44) biome = "Arid & desert";
  else if (g > r && g > b) biome = "Temperate land";
  return { elevation, isOcean, isMagma, biome };
}

// Spatial bucket table over the icosahedral globe mesh for O(1) hover elevation & biome lookup.
export function createGlobeLookup(sphere: SphereWorldInfo) {
  const { globe, seaLevel } = sphere;
  const hasOcean = seaLevel > -50000;
  const count = globe.elevations.length;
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
      // Search the 3×3 neighborhood of bins (and wider near poles where longitude bins converge).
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
        // Fallback scan if a sparse polar bin was empty.
        for (let v = 0; v < count; v++) {
          const dot = globe.positions[v * 3] * ux + globe.positions[v * 3 + 1] * uy + globe.positions[v * 3 + 2] * uz;
          if (dot > bestDot) {
            bestDot = dot;
            best = v;
          }
        }
      }
      return classifyBiome(
        globe.colors[best * 3],
        globe.colors[best * 3 + 1],
        globe.colors[best * 3 + 2],
        globe.elevations[best],
        seaLevel,
        hasOcean,
      );
    },
  };
}

export type GlobeLookup = ReturnType<typeof createGlobeLookup>;
