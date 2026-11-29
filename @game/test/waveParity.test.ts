import assert from "node:assert/strict";
import test from "node:test";
import { Vector3 } from "three/webgpu";
import type { WaveFrame } from "../contract/GameBridge";
import { createWaveField } from "../src/water/service/WaveField";

test("WaveField freezes wave clock when paused and enforces Battjes-Janssen coastal amplitude cap (DREV-019)", () => {
  const wf = createWaveField();
  const origin = new Vector3(0, 0, 0);
  const paused: WaveFrame = {
    seaLevel: 0,
    tideHeight: 0.25,
    windSpeed: 10,
    significantHeight: 0,
    waveEnergy: 0,
    springNeap: 0.5,
    time: 9.0,
    components: [],
    impulses: [],
  };
  wf.update(paused, origin, 1 / 60);
  assert.equal(wf.nodes.waveMeta.value.x, 9.0);
  // 600 paused frames with unchanged `waves.time` must hold simTime at 9.0 (zero drift).
  for (let i = 0; i < 600; i++) wf.update(paused, origin, 1 / 60);
  assert.equal(wf.nodes.waveMeta.value.x, 9.0, "paused wave clock must not drift");
  // Zero-spectrum ocean surface height equals exact seaLevel + tideHeight everywhere.
  assert.equal(wf.surfaceHeightAt(paused, 12.5, -7.2, -3.0), 0.25);

  // Large storm wave in shallow 0.5 m water must respect Battjes-Janssen cap (maxAmp = 0.44 * 0.5 = 0.22 m).
  const storm: WaveFrame = {
    ...paused,
    significantHeight: 6.0,
    components: [{ dirX: 1, dirZ: 0, amplitude: 3.0, wavelength: 40, speed: 8, steepness: 0.4, phase: 0 }],
  };
  wf.update(storm, origin, 1 / 60);
  let maxDeviation = 0;
  for (let x = 0; x < 40; x += 0.5) {
    const y = wf.surfaceHeightAt(storm, x, 0, -0.25)!; // bedDepth = 0.25 - (-0.25) = 0.5 m
    maxDeviation = Math.max(maxDeviation, Math.abs(y - 0.25));
  }
  assert.ok(maxDeviation < 0.25, `expected shallow 0.5 m wave capped below 0.25 m, got ${maxDeviation}`);
  wf.dispose();
});
