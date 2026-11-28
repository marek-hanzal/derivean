import type { Point } from "../../../contract/GameBridge";

export type Extent = [number, number];

// Diagnostic visualization lens modes for the 3D globe terrain & weather inspector (keys 1..7).
export type GlobeLensId = 0 | 1 | 2 | 3 | 4 | 5 | 6;

export interface GlobeInspectorState {
  lens: GlobeLensId;
  showPlates: boolean;
  showGrid: boolean;
  flatLit: boolean;
}

// Orbit camera looking at the centre of the unit planet sphere in ECEF (+Z north, +X 0°E, +Y 90°E).
export interface GlobeView {
  // Radians, [-MaxLat, +MaxLat].
  lat: number;
  // Radians, wrapped to [-π, π].
  lon: number;
  // Camera distance from planet centre in planet radii (1.045 .. 3.4).
  distance: number;
}

export interface GlobeCellSample {
  elevation: number;
  isOcean: boolean;
  isMagma: boolean;
  biome: string;
  slopeDeg: number;
  tpiMeters: number;
  tempC: number;
  precipMmYr: number;
  climateZone: string;
  crustKm: number;
  plateDistKm: number;
  plateKind: number;
}

export interface GlobeHit extends GlobeCellSample {
  dir: Point;
  lat: number;
  lon: number;
}
