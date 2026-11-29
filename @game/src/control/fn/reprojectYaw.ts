import type { Point } from "../../../contract/GameBridge";

// Projects the observer's horizontal look heading cleanly across a floating-origin ENU basis change
// (polar parallel transport or global map teleport) so yaw never jumps discontinuously (DREV-034).
export function reprojectYaw(
  yaw: number,
  prevEast: Point,
  prevSouth: Point,
  nextEast: Point,
  nextSouth: Point,
): number {
  const sin = Math.sin(yaw);
  const cos = Math.cos(yaw);
  // Local horizontal forward direction is (-sin(yaw), 0, -cos(yaw)) in (East, Up, South).
  const fx = -sin * prevEast[0] - cos * prevSouth[0];
  const fy = -sin * prevEast[1] - cos * prevSouth[1];
  const fz = -sin * prevEast[2] - cos * prevSouth[2];
  const nextX = fx * nextEast[0] + fy * nextEast[1] + fz * nextEast[2];
  const nextZ = fx * nextSouth[0] + fy * nextSouth[1] + fz * nextSouth[2];
  if (Math.hypot(nextX, nextZ) < 1e-4) return yaw;
  return Math.atan2(-nextX, -nextZ);
}
