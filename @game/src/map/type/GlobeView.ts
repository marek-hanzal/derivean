import type { Point } from "../../../contract/GameBridge";

export type Extent = [number, number];

// Orbit camera looking at the centre of the unit planet sphere in ECEF (+Z north, +X 0°E, +Y 90°E).
export interface GlobeView {
  // Radians, [-MaxLat, +MaxLat].
  lat: number;
  // Radians, wrapped to [-π, π].
  lon: number;
  // Camera distance from planet centre in planet radii (1.04 .. 3.4).
  distance: number;
}

export interface GlobeCellSample {
  elevation: number;
  isOcean: boolean;
  isMagma: boolean;
  biome: string;
}

export interface GlobeHit extends GlobeCellSample {
  dir: Point;
  lat: number;
  lon: number;
}
