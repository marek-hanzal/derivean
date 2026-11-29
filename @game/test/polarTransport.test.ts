import assert from "node:assert/strict";
import { describe, it } from "node:test";
import { reprojectYaw } from "../src/control/fn/reprojectYaw";

describe("DREV-034: polar parallel-transport yaw continuity", () => {
  it("preserves world ECEF heading across a 90-degree tangent basis rotation", () => {
    // Old basis: east = (1, 0, 0), south = (0, -1, 0); yaw = 0 faces -south = (0, 1, 0).
    // New basis rotated 90 deg CCW: east = (0, 1, 0), south = (1, 0, 0).
    // World forward (0, 1, 0) now aligns with +nextEast, which is yaw = -pi/2 since local forward = (-sin yaw, 0, -cos yaw).
    const nextYaw = reprojectYaw(0, [1, 0, 0], [0, -1, 0], [0, 1, 0], [1, 0, 0]);
    const localFwdX = -Math.sin(nextYaw);
    const localFwdZ = -Math.cos(nextYaw);
    const worldFwd: [number, number, number] = [
      localFwdX * 0 + localFwdZ * 1,
      localFwdX * 1 + localFwdZ * 0,
      0,
    ];
    assert.ok(Math.abs(worldFwd[0]) < 1e-12 && Math.abs(worldFwd[1] - 1) < 1e-12,
      `expected world forward (0, 1, 0), got ${JSON.stringify(worldFwd)}`);
  });

  it("keeps yaw nearly unchanged across a small parallel-transport recenter step", () => {
    const theta = 0.015; // ~95 km arc
    const prevEast: [number, number, number] = [1, 0, 0];
    const prevSouth: [number, number, number] = [0, -1, 0];
    const nextEast: [number, number, number] = [Math.cos(theta), 0, -Math.sin(theta)];
    const nextSouth: [number, number, number] = [0, -1, 0];
    const yaw0 = 0.73;
    const yaw1 = reprojectYaw(yaw0, prevEast, prevSouth, nextEast, nextSouth);
    assert.ok(Math.abs(yaw1 - yaw0) < 0.001, `expected tiny yaw shift < 0.001 rad, got ${Math.abs(yaw1 - yaw0)}`);
  });
});
