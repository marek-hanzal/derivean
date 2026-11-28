import type { Point } from "../../../contract/GameBridge";
import type { Extent, GlobeView } from "../type/GlobeView";

export const GlobeFovY = (40 * Math.PI) / 180;
export const MinDistance = 1.045;
export const MaxDistance = 3.4;
export const DefaultDistance = 2.45;
export const MaxLat = (85 * Math.PI) / 180;

const TanHalfFov = Math.tan(GlobeFovY * 0.5);
const NearClip = 0.005;
const FarClip = 16.0;

export function unitFromLatLon(lat: number, lon: number): Point {
  const c = Math.cos(lat);
  return [c * Math.cos(lon), c * Math.sin(lon), Math.sin(lat)];
}

export function latLonFromUnit([x, y, z]: Point): { lat: number; lon: number } {
  const len = Math.hypot(x, y, z) || 1;
  return { lat: Math.asin(Math.max(-1, Math.min(1, z / len))), lon: Math.atan2(y, x) };
}

export function normalizePoint([x, y, z]: Point): Point {
  const len = Math.hypot(x, y, z) || 1;
  return [x / len, y / len, z / len];
}

export function wrapLon(lon: number): number {
  let wrapped = (lon + Math.PI) % (2 * Math.PI);
  if (wrapped < 0) wrapped += 2 * Math.PI;
  return wrapped - Math.PI;
}

export function clampView(view: GlobeView): GlobeView {
  return {
    lat: Math.max(-MaxLat, Math.min(MaxLat, view.lat)),
    lon: wrapLon(view.lon),
    distance: Math.max(MinDistance, Math.min(MaxDistance, view.distance)),
  };
}

export interface CameraBasis {
  eye: Point;
  right: Point;
  up: Point;
  forward: Point;
}

// Right-handed ECEF camera basis with geographic north (+Z) kept upright on screen.
export function cameraBasis(view: GlobeView): CameraBasis {
  const u = unitFromLatLon(view.lat, view.lon);
  const eye: Point = [u[0] * view.distance, u[1] * view.distance, u[2] * view.distance];
  const forward: Point = [-u[0], -u[1], -u[2]];
  // cross(forward, (0, 0, 1)) = (forward.y, -forward.x, 0)
  const rx = forward[1];
  const ry = -forward[0];
  const rLen = Math.hypot(rx, ry) || 1;
  const right: Point = [rx / rLen, ry / rLen, 0];
  // cross(right, forward)
  const up: Point = [
    right[1] * forward[2] - right[2] * forward[1],
    right[2] * forward[0] - right[0] * forward[2],
    right[0] * forward[1] - right[1] * forward[0],
  ];
  return { eye, right, up, forward };
}

// Column-major WebGPU clip matrix (depth in [0, 1], +Y up in NDC).
export function writeViewProjection(view: GlobeView, aspect: number, out: Float32Array, offset = 0): CameraBasis {
  const basis = cameraBasis(view);
  const { eye, right, up, forward } = basis;
  const fy = 1 / TanHalfFov;
  const fx = fy / Math.max(1e-4, aspect);
  const a = FarClip / (FarClip - NearClip);
  const b = (-NearClip * FarClip) / (FarClip - NearClip);
  const tx = -(eye[0] * right[0] + eye[1] * right[1] + eye[2] * right[2]);
  const ty = -(eye[0] * up[0] + eye[1] * up[1] + eye[2] * up[2]);
  const tz = -(eye[0] * forward[0] + eye[1] * forward[1] + eye[2] * forward[2]);

  out[offset + 0] = fx * right[0];
  out[offset + 1] = fy * up[0];
  out[offset + 2] = a * forward[0];
  out[offset + 3] = forward[0];

  out[offset + 4] = fx * right[1];
  out[offset + 5] = fy * up[1];
  out[offset + 6] = a * forward[1];
  out[offset + 7] = forward[1];

  out[offset + 8] = fx * right[2];
  out[offset + 9] = fy * up[2];
  out[offset + 10] = a * forward[2];
  out[offset + 11] = forward[2];

  out[offset + 12] = fx * tx;
  out[offset + 13] = fy * ty;
  out[offset + 14] = a * tz + b;
  out[offset + 15] = tz;
  return basis;
}

// Shared 5x radial relief displacement matching globeShader.ts (DREV-033).
export function globeReliefRadius(elev: number, isOcean: boolean, seaLevel: number, radius: number): number {
  const isHadean = seaLevel <= -50000;
  const relElev = isHadean ? elev + 4000 : (isOcean ? 0 : elev - seaLevel);
  const clamped = Math.max(-0.002, Math.min(0.0028, relElev / Math.max(radius, 1)));
  return 1 + clamped * 5;
}

export function screenRay(view: GlobeView, [width, height]: Extent, px: number, py: number): { eye: Point; dir: Point } | null {
  if (width < 1 || height < 1) return null;
  const aspect = width / height;
  const ndcX = (2 * px) / width - 1;
  const ndcY = 1 - (2 * py) / height;
  const { eye, right, up, forward } = cameraBasis(view);
  const sx = ndcX * aspect * TanHalfFov;
  const sy = ndcY * TanHalfFov;
  const dx = forward[0] + right[0] * sx + up[0] * sy;
  const dy = forward[1] + right[1] * sx + up[1] * sy;
  const dz = forward[2] + right[2] * sx + up[2] * sy;
  const dLen = Math.hypot(dx, dy, dz) || 1;
  return { eye, dir: [dx / dLen, dy / dLen, dz / dLen] };
}

// Exact analytical ray-sphere intersection against the unit planet sphere.
export function raySphereHit(view: GlobeView, extent: Extent, px: number, py: number): Point | null {
  const ray = screenRay(view, extent, px, py);
  if (!ray) return null;
  const { eye, dir: [rx, ry, rz] } = ray;
  const b = eye[0] * rx + eye[1] * ry + eye[2] * rz;
  const c = eye[0] * eye[0] + eye[1] * eye[1] + eye[2] * eye[2] - 1;
  const disc = b * b - c;
  if (disc < 0) return null;
  const t = -b - Math.sqrt(disc);
  if (t <= 0) return null;
  return normalizePoint([eye[0] + t * rx, eye[1] + t * ry, eye[2] + t * rz]);
}

// Projects an ECEF point at radial distance `radius` (default 1, or displaced surface radius from globeLookup)
// onto CSS pixels and reports whether it lies on the camera-facing hemisphere (DREV-033).
export function projectToScreen(
  view: GlobeView,
  [width, height]: Extent,
  dir: Point,
  radius = 1,
): { x: number; y: number; visible: boolean } {
  const aspect = width / Math.max(1, height);
  const { eye, right, up, forward } = cameraBasis(view);
  const px = dir[0] * radius;
  const py = dir[1] * radius;
  const pz = dir[2] * radius;
  const front = px * eye[0] + py * eye[1] + pz * eye[2] >= radius * radius - 0.002;
  const vx = px - eye[0];
  const vy = py - eye[1];
  const vz = pz - eye[2];
  const cx = vx * right[0] + vy * right[1] + vz * right[2];
  const cy = vx * up[0] + vy * up[1] + vz * up[2];
  const cz = vx * forward[0] + vy * forward[1] + vz * forward[2];
  if (cz <= NearClip) return { x: -100, y: -100, visible: false };
  const ndcX = cx / (cz * aspect * TanHalfFov);
  const ndcY = cy / (cz * TanHalfFov);
  const x = (ndcX + 1) * 0.5 * width;
  const y = (1 - ndcY) * 0.5 * height;
  return { x, y, visible: front && x >= -24 && y >= -24 && x <= width + 24 && y <= height + 24 };
}

export function greatCircleKm(a: Point, b: Point, radiusMeters: number): number {
  const dot = Math.max(-1, Math.min(1, a[0] * b[0] + a[1] * b[1] + a[2] * b[2]));
  return (Math.acos(dot) * radiusMeters) / 1000;
}

export function formatLatLon(latRad: number, lonRad: number): string {
  const latDeg = (latRad * 180) / Math.PI;
  const lonDeg = (lonRad * 180) / Math.PI;
  return `${Math.abs(latDeg).toFixed(2)}°${latDeg >= 0 ? "N" : "S"} · ${Math.abs(lonDeg).toFixed(2)}°${lonDeg >= 0 ? "E" : "W"}`;
}
