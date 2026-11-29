import type { StormFrame } from "../../../contract/GameBridge";

// Pure vertical precipitation & storm-space lightning geometry helpers (DREV-021).

function smoothstep(edge0: number, edge1: number, x: number): number {
  const t = Math.max(0, Math.min(1, (x - edge0) / Math.max(1e-6, edge1 - edge0)));
  return t * t * (3 - 2 * t);
}

// Attenuates near-camera precipitation smoothly to 0 above the precipitating cloud base (or above 2.5 km AGL
// for surface-lifted dust storms), eliminating rain/snow particles in the stratosphere or above cloud tops.
export function precipAltitudeScale(
  eyeY: number,
  groundY: number | null,
  cloudBaseY: number | null,
  kind: "rain" | "snow" | "dust",
): number {
  if (kind === "dust") {
    if (groundY === null) return 1;
    const agl = eyeY - groundY;
    if (agl >= 2500) return 0;
    return 1 - smoothstep(1200, 2500, agl);
  }
  if (cloudBaseY !== null) {
    if (eyeY >= cloudBaseY + 25) return 0;
    return 1 - smoothstep(cloudBaseY - 95, cloudBaseY + 25, eyeY);
  }
  if (groundY !== null) {
    const agl = eyeY - groundY;
    if (agl >= 4500) return 0;
    return 1 - smoothstep(3200, 4500, agl);
  }
  return 1;
}

export interface StormStrikePlacement {
  top: [number, number, number];
  bot: [number, number, number];
  midWorld: [number, number, number];
  skyDir: [number, number, number];
}

// Places a lightning discharge in observer-independent world storm space (around an active supercell funnel
// or deterministic 4 km storm cell) with true geometric `skyDir = normalize(mid - eye)` and no +420 m floor,
// so high-altitude observers above the storm see flashes below them rather than floating in the stratosphere.
export function stormLightningPlacement(
  eye: readonly [number, number, number],
  groundY: number | null,
  storm: StormFrame | undefined,
  inv2R: number,
  u0: number,
  u1: number,
  u2: number,
  u3: number,
  u4: number,
): StormStrikePlacement {
  const cellSpan = 4000;
  let anchorX: number;
  let anchorZ: number;
  let anchorGround: number;
  if (storm && storm.tornadoStrength > 0.02) {
    anchorX = storm.tornadoPos[0];
    anchorZ = storm.tornadoPos[2];
    anchorGround = storm.tornadoPos[1];
  } else {
    // Deterministic 4 km world-space storm cell center (independent of sub-cell camera motion).
    anchorX = Math.floor(eye[0] / cellSpan) * cellSpan + cellSpan * 0.5;
    anchorZ = Math.floor(eye[2] / cellSpan) * cellSpan + cellSpan * 0.5;
    anchorGround = groundY ?? Math.min(eye[1], 0);
  }
  const spread = storm && storm.tornadoStrength > 0.02 ? 1400 : 1850;
  const az = u0 * Math.PI * 2;
  const rad = 180 + u1 * spread;
  const bx = anchorX + Math.cos(az) * rad;
  const bz = anchorZ + Math.sin(az) * rad;
  const dxEye = bx - eye[0];
  const dzEye = bz - eye[2];
  const drop = (dxEye * dxEye + dzEye * dzEye) * inv2R;
  const botY = anchorGround - drop - 15;
  const topY = botY + 950 + u2 * 950;
  const topX = bx + (u3 - 0.5) * 380;
  const topZ = bz + (u4 - 0.5) * 380;
  const midX = (bx + topX) * 0.5;
  const midY = (botY + topY) * 0.5;
  const midZ = (bz + topZ) * 0.5;
  const sx = midX - eye[0];
  const sy = midY - eye[1];
  const sz = midZ - eye[2];
  const sLen = Math.hypot(sx, sy, sz) || 1;
  return {
    top: [topX, topY, topZ],
    bot: [bx, botY, bz],
    midWorld: [midX, topY - 120, midZ],
    skyDir: [sx / sLen, sy / sLen, sz / sLen],
  };
}
