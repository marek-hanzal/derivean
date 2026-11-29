// Cohesive 3D globe icosahedral mesh lookup, displaced-relief Möller–Trumbore ray picker & climate belt classifier (~272 lines).
import type { Point, SphereWorldInfo } from "../../../contract/GameBridge";
import type { Extent, GlobeCellSample, GlobeView } from "../type/GlobeView";
import { globeReliefRadius, normalizePoint, raySphereHit, screenRay } from "./globeMath";

const LatBins = 90;
const LonBins = 180;

// Annual Climate Belts classified from simulated annual mean temperature (°C) & annual precipitation (mm/yr).
// Uses explicit annual belt names rather than monthly Köppen-Geiger codes (DREV-043).
export function classifyClimateZone(tempC: number, precipMmYr: number, isOcean: boolean, hasOcean: boolean): string {
  if (!hasOcean) return "Hadean / Arid";
  if (isOcean) {
    if (tempC >= 20) return "Tropical sea";
    if (tempC >= 12) return "Subtropical sea";
    if (tempC >= 2) return "Temperate sea";
    return "Polar sea";
  }
  if (tempC < -8) return "Polar ice";
  if (tempC < -1) return "Tundra";
  const aridMm = Math.max(140, 220 + tempC * 16);
  if (precipMmYr < aridMm * 0.5) return tempC >= 16 ? "Hot desert" : "Cold desert";
  if (precipMmYr < aridMm) return tempC >= 16 ? "Hot steppe" : "Cold steppe";
  if (tempC >= 18) return precipMmYr >= 1650 ? "Wet tropical" : "Subhumid tropical";
  if (tempC >= 12.5 && precipMmYr < 950) return "Warm dry-subtropical";
  if (tempC >= 6) return "Temperate";
  return "Boreal / Taiga";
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
  const triBuckets: number[][] = Array.from({ length: LatBins * LonBins }, () => []);
  const dispRad = new Float32Array(count);
  const dispPos = new Float32Array(count * 3);

  const binOf = (ux: number, uy: number, uz: number) => {
    const lat = Math.asin(Math.max(-1, Math.min(1, uz)));
    const lon = Math.atan2(uy, ux);
    const j = Math.max(0, Math.min(LatBins - 1, Math.floor(((lat + Math.PI * 0.5) / Math.PI) * LatBins)));
    const i = Math.max(0, Math.min(LonBins - 1, Math.floor(((lon + Math.PI) / (2 * Math.PI)) * LonBins)));
    return [i, j] as const;
  };

  for (let v = 0; v < count; v++) {
    const ux = globe.positions[v * 3];
    const uy = globe.positions[v * 3 + 1];
    const uz = globe.positions[v * 3 + 2];
    const elev = globe.elevations[v];
    const isOcean = hasOcean && (hasOceanMask ? globe.ocean![v] > 0.5 : elev <= seaLevel + 0.5);
    const r = globeReliefRadius(elev, isOcean, seaLevel, radius);
    dispRad[v] = r;
    dispPos[v * 3 + 0] = ux * r;
    dispPos[v * 3 + 1] = uy * r;
    dispPos[v * 3 + 2] = uz * r;
    const [i, j] = binOf(ux, uy, uz);
    buckets[j * LonBins + i].push(v);
  }

  const triCount = Math.floor((globe.indices?.length ?? 0) / 3);
  const triStamp = new Uint32Array(triCount);
  let stampSeq = 0;
  for (let t = 0; t < triCount; t++) {
    const a = globe.indices[t * 3 + 0];
    const b = globe.indices[t * 3 + 1];
    const c = globe.indices[t * 3 + 2];
    const [ia, ja] = binOf(globe.positions[a * 3], globe.positions[a * 3 + 1], globe.positions[a * 3 + 2]);
    const [ib, jb] = binOf(globe.positions[b * 3], globe.positions[b * 3 + 1], globe.positions[b * 3 + 2]);
    const [ic, jc] = binOf(globe.positions[c * 3], globe.positions[c * 3 + 1], globe.positions[c * 3 + 2]);
    const j0 = Math.max(0, Math.min(ja, jb, jc));
    const j1 = Math.min(LatBins - 1, Math.max(ja, jb, jc));
    const iMin = Math.min(ia, ib, ic);
    const iMax = Math.max(ia, ib, ic);
    const polar = j0 <= 1 || j1 >= LatBins - 2;
    const wraps = iMax - iMin > LonBins / 2;
    for (let j = j0; j <= j1; j++) {
      if (polar) {
        for (let i = 0; i < LonBins; i++) triBuckets[j * LonBins + i].push(t);
      } else if (!wraps) {
        for (let i = iMin; i <= iMax; i++) triBuckets[j * LonBins + i].push(t);
      } else {
        const hi = Math.min(ia < LonBins / 2 ? ia + LonBins : ia, ib < LonBins / 2 ? ib + LonBins : ib, ic < LonBins / 2 ? ic + LonBins : ic);
        const lo = Math.max(ia < LonBins / 2 ? ia + LonBins : ia, ib < LonBins / 2 ? ib + LonBins : ib, ic < LonBins / 2 ? ic + LonBins : ic);
        for (let ii = hi; ii <= lo; ii++) triBuckets[j * LonBins + (ii % LonBins)].push(t);
      }
    }
  }

  function intersectTri(ox: number, oy: number, oz: number, dx: number, dy: number, dz: number, tri: number): number {
    const ia = globe.indices[tri * 3 + 0] * 3;
    const ib = globe.indices[tri * 3 + 1] * 3;
    const ic = globe.indices[tri * 3 + 2] * 3;
    const ax = dispPos[ia], ay = dispPos[ia + 1], az = dispPos[ia + 2];
    const e1x = dispPos[ib] - ax, e1y = dispPos[ib + 1] - ay, e1z = dispPos[ib + 2] - az;
    const e2x = dispPos[ic] - ax, e2y = dispPos[ic + 1] - ay, e2z = dispPos[ic + 2] - az;
    const px = dy * e2z - dz * e2y;
    const py = dz * e2x - dx * e2z;
    const pz = dx * e2y - dy * e2x;
    const det = e1x * px + e1y * py + e1z * pz;
    if (Math.abs(det) < 1e-12) return -1;
    const invDet = 1 / det;
    const tx = ox - ax, ty = oy - ay, tz = oz - az;
    const u = (tx * px + ty * py + tz * pz) * invDet;
    if (u < -1e-6 || u > 1 + 1e-6) return -1;
    const qx = ty * e1z - tz * e1y;
    const qy = tz * e1x - tx * e1z;
    const qz = tx * e1y - ty * e1x;
    const v = (dx * qx + dy * qy + dz * qz) * invDet;
    if (v < -1e-6 || u + v > 1 + 1e-6) return -1;
    const t = (e2x * qx + e2y * qy + e2z * qz) * invDet;
    return t > 0 ? t : -1;
  }

  function nearestVertex([ux, uy, uz]: Point): number {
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
    return best;
  }

  return {
    // Exact displaced surface radius at unit direction `dir` (matches globeShader.ts 5x relief; DREV-033).
    surfaceRadius(dir: Point): number {
      if (triCount > 0) {
        const [ci, cj] = binOf(dir[0], dir[1], dir[2]);
        const list = triBuckets[cj * LonBins + ci];
        for (let k = 0; k < list.length; k++) {
          const r = intersectTri(0, 0, 0, dir[0], dir[1], dir[2], list[k]);
          if (r > 0) return r;
        }
      }
      return dispRad[nearestVertex(dir)];
    },
    // Exact ray-pick against the 5x relief-displaced icosahedral mesh so clicks/hovers land on drawn peaks (DREV-033).
    pick(view: GlobeView, extent: Extent, px: number, py: number): Point | null {
      if (triCount === 0) return raySphereHit(view, extent, px, py);
      const ray = screenRay(view, extent, px, py);
      if (!ray) return null;
      const { eye: [ox, oy, oz], dir: [dx, dy, dz] } = ray;
      const rMax = 1.015;
      const b = ox * dx + oy * dy + oz * dz;
      const o2 = ox * ox + oy * oy + oz * oz;
      const discMax = b * b - (o2 - rMax * rMax);
      if (discMax < 0) return null;
      const sMax = Math.sqrt(discMax);
      const tEnter = Math.max(0.001, -b - sMax);
      let tExit = -b + sMax;
      const rMin = 0.988;
      const discMin = b * b - (o2 - rMin * rMin);
      if (discMin >= 0) {
        const tInner = -b - Math.sqrt(discMin);
        if (tInner > tEnter) tExit = Math.min(tExit, tInner + 0.005);
      }
      if (tExit <= tEnter) return null;

      stampSeq = (stampSeq + 1) >>> 0;
      if (stampSeq === 0) { triStamp.fill(0); stampSeq = 1; }
      const steps = Math.max(2, Math.min(96, Math.ceil((tExit - tEnter) / 0.006)));
      let bestT = Infinity;
      for (let s = 0; s <= steps; s++) {
        const t = tEnter + ((tExit - tEnter) * s) / steps;
        if (t > bestT + 0.015) break;
        const x = ox + dx * t, y = oy + dy * t, z = oz + dz * t;
        const len = Math.hypot(x, y, z) || 1;
        const [ci, cj] = binOf(x / len, y / len, z / len);
        const lonPad = cj <= 2 || cj >= LatBins - 3 ? 2 : 1;
        for (let dj = -1; dj <= 1; dj++) {
          const j = Math.max(0, Math.min(LatBins - 1, cj + dj));
          for (let di = -lonPad; di <= lonPad; di++) {
            const i = (ci + di + LonBins) % LonBins;
            const list = triBuckets[j * LonBins + i];
            for (let k = 0; k < list.length; k++) {
              const tri = list[k];
              if (triStamp[tri] === stampSeq) continue;
              triStamp[tri] = stampSeq;
              const hit = intersectTri(ox, oy, oz, dx, dy, dz, tri);
              if (hit > 0 && hit < bestT) bestT = hit;
            }
          }
        }
      }
      if (!Number.isFinite(bestT)) return null;
      return normalizePoint([ox + dx * bestT, oy + dy * bestT, oz + dz * bestT]);
    },
    sample(dir: Point): GlobeCellSample {
      const best = nearestVertex(dir);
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
