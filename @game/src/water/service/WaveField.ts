import { DataTexture, FloatType, NearestFilter, RGBAFormat, Vector3, Vector4 } from "three/webgpu";
import { uniform } from "three/tsl";
import type { WaveFrame } from "../../../contract/GameBridge";
import type { WaveNodes } from "../type/WaveNodes";

const TableWidth = 16;
const TableHeight = 2;

function waveFract(x: number): number {
  return x - Math.floor(x);
}

// Bit-aligned value noise matching GPU waveSurface.ts & C++ Waves.cpp so underwater camera submergence
// agrees exactly with rendered 3D crests and authoritative player buoyancy.
function waveHash(px: number, pz: number): number {
  const qx = waveFract(px * 127.1);
  const qz = waveFract(pz * 311.7);
  const d = qx * (qx + 34.5) + qz * (qz + 34.5);
  return waveFract((qx + d) * (qz + d));
}

function waveNoise(px: number, pz: number): number {
  const ix = Math.floor(px);
  const iz = Math.floor(pz);
  const fx = px - ix;
  const fz = pz - iz;
  const ux = fx * fx * (3 - 2 * fx);
  const uz = fz * fz * (3 - 2 * fz);
  const a = waveHash(ix, iz);
  const b = waveHash(ix + 1, iz);
  const c = waveHash(ix, iz + 1);
  const d = waveHash(ix + 1, iz + 1);
  const lo = a + (b - a) * ux;
  const hi = c + (d - c) * ux;
  return lo + (hi - lo) * uz;
}

export function createWaveField() {
  const data = new Float32Array(TableWidth * TableHeight * 4);
  const waveTable = new DataTexture(data, TableWidth, TableHeight, RGBAFormat, FloatType);
  waveTable.minFilter = waveTable.magFilter = NearestFilter;
  waveTable.generateMipmaps = false;
  waveTable.needsUpdate = true;

  const nodes: WaveNodes = {
    waveTable,
    waveMeta: uniform(new Vector4(0, 0, 2, 0)),
    waveStats: uniform(new Vector4(0.26, 0.5, 0, 0)),
    waveOrigin: uniform(new Vector4(0, 0, 0, -10)),
    waterAbsorb: uniform(new Vector3(0.36, 0.055, 0.018)),
    waterScatter: uniform(new Vector3(0.0016, 0.014, 0.032)),
  };

  let simTime = 0;
  let lastFrameTime = -1;
  let lastUploadedWaves: WaveFrame | undefined;
  let tableInitialized = false;

  return {
    nodes,
    update(waves: WaveFrame | undefined, origin: Vector3, dt: number) {
      if (waves) {
        if (lastFrameTime < 0 || Math.abs(waves.time - lastFrameTime) > 1.5) {
          simTime = waves.time;
        } else if (waves.time > lastFrameTime) {
          simTime = Math.min(waves.time, simTime + Math.min(0.05, Math.max(0, dt)));
          simTime += (waves.time - simTime) * 0.25;
        } else {
          // Engine clock paused or unchanged: hold authoritative wave clock with zero drift (DREV-019).
          simTime = waves.time;
        }
        lastFrameTime = waves.time;

        nodes.waveMeta.value.set(simTime, waves.tideHeight, waves.windSpeed, waves.seaLevel);
        const impCount = Math.min(8, waves.impulses.length);
        nodes.waveStats.value.set(waves.significantHeight, waves.springNeap, waves.rainIntensity ?? 0, impCount);
        nodes.waveOrigin.value.set(origin.x, origin.y, origin.z, -10);
        if (waves.absorption) {
          const ease = 1 - Math.exp(-3 * Math.min(0.1, Math.max(0, dt)));
          nodes.waterAbsorb.value.x += (waves.absorption[0] - nodes.waterAbsorb.value.x) * ease;
          nodes.waterAbsorb.value.y += (waves.absorption[1] - nodes.waterAbsorb.value.y) * ease;
          nodes.waterAbsorb.value.z += (waves.absorption[2] - nodes.waterAbsorb.value.z) * ease;
        }
        if (waves.scatter) {
          const ease = 1 - Math.exp(-3 * Math.min(0.1, Math.max(0, dt)));
          nodes.waterScatter.value.x += (waves.scatter[0] - nodes.waterScatter.value.x) * ease;
          nodes.waterScatter.value.y += (waves.scatter[1] - nodes.waterScatter.value.y) * ease;
          nodes.waterScatter.value.z += (waves.scatter[2] - nodes.waterScatter.value.z) * ease;
        }

        // Only upload the 16x2 wave-component/impulse DataTexture when wave coefficients or impulses actually change.
        if (waves !== lastUploadedWaves) {
          lastUploadedWaves = waves;
          let dirty = !tableInitialized;
          const set = (idx: number, val: number) => {
            const f = Math.fround(val);
            if (Math.abs(data[idx] - f) > 1e-5) {
              data[idx] = f;
              dirty = true;
            }
          };
          const comps = waves.components;
          for (let i = 0; i < 6; i++) {
            const c = comps[i];
            const row0 = i * 4;
            const row1 = (TableWidth + i) * 4;
            if (c && c.wavelength > 1e-3) {
              set(row0 + 0, c.dirX);
              set(row0 + 1, c.dirZ);
              set(row0 + 2, c.amplitude);
              set(row0 + 3, (Math.PI * 2) / c.wavelength);
              set(row1 + 0, c.speed);
              set(row1 + 1, c.steepness);
              set(row1 + 2, c.phase);
              set(row1 + 3, 0);
            } else {
              set(row0 + 2, 0);
              set(row0 + 3, 0);
            }
          }
          for (let j = 0; j < 8; j++) {
            const row0 = (8 + j) * 4;
            const row1 = (TableWidth + 8 + j) * 4;
            if (j < impCount) {
              const imp = waves.impulses[j];
              set(row0 + 0, imp.origin[0]);
              set(row0 + 1, imp.origin[2]);
              set(row0 + 2, imp.startTime);
              set(row0 + 3, imp.amplitude);
              set(row1 + 0, imp.wavelength);
              set(row1 + 1, imp.speed);
              set(row1 + 2, imp.damping);
              set(row1 + 3, imp.kind);
            } else {
              set(row0 + 3, 0);
            }
          }
          if (dirty) {
            tableInitialized = true;
            waveTable.needsUpdate = true;
          }
        }
      } else {
        simTime += Math.min(0.05, Math.max(0, dt));
        nodes.waveMeta.value.x = simTime;
        nodes.waveStats.value.z = 0;
        nodes.waveOrigin.value.set(origin.x, origin.y, origin.z, -10);
      }
    },
    setEyeDepth(eyeDepthCenter: number) {
      nodes.waveOrigin.value.w = eyeDepthCenter;
    },
    // Evaluates the instantaneous wave + tide + barometric surge + impulse surface height (world Y) at (worldX, worldZ)
    // using the exact C++ Waves.cpp & GPU waveSurface.ts Battjes & Janssen (1978) depth-limited formula (DREV-019).
    surfaceHeightAt(waves: WaveFrame | undefined, worldX: number, worldZ: number, groundY: number | null = null): number | null {
      if (!waves || waves.seaLevel <= -50000) return null;
      const t = nodes.waveMeta.value.x;
      const baseH = waves.seaLevel + waves.tideHeight;
      let h = baseH;
      let depthDamp = 1;
      let maxAmp = Infinity;
      let impShoal = 1;
      if (groundY !== null) {
        const bedDepth = baseH - groundY;
        const d = Math.max(0.02, bedDepth);
        const s1 = Math.max(0, Math.min(1, (bedDepth + 0.75) / 6.25));
        const s2 = Math.max(0, Math.min(1, (bedDepth + 0.85) / 1.2));
        depthDamp = (s1 * s1 * (3 - 2 * s1)) * 0.88 + (s2 * s2 * (3 - 2 * s2)) * 0.12;
        maxAmp = 0.44 * Math.max(0.20, d);
        impShoal = 1 + 0.45 * Math.exp(-d * 0.35);
      }

      // 1-step inverse Gerstner XZ correction matching C++ sampleWaveField & GPU evalOceanSurfaceY.
      let dispX = 0;
      let dispZ = 0;
      for (let i = 0; i < waves.components.length; i++) {
        const c = waves.components[i];
        if (!c || c.amplitude <= 1e-5 || c.wavelength <= 1e-3) continue;
        const k = (Math.PI * 2) / c.wavelength;
        const perpX = -c.dirZ;
        const perpZ = c.dirX;
        const along = c.dirX * worldX + c.dirZ * worldZ;
        const across = perpX * worldX + perpZ * worldZ;
        const cellX = along * k * 0.16 - t * c.speed * k * 0.08 + i * 3.7;
        const cellY = across * k * 0.34 + i * 5.3;
        const localBend = (waveNoise(cellX * 1.15, cellY * 1.15) - 0.5) * 3.4
          + (waveNoise(cellX * 0.52 + 9.1, cellY * 0.52 + 4.3) - 0.5) * 2.2;
        const groupEnv = 0.28 + 1.22 * waveNoise(cellX, cellY);
        const amp = Math.min(c.amplitude * depthDamp * groupEnv, maxAmp);
        const q = c.steepness / Math.max(1, k * amp * 6);
        const theta = k * (along - c.speed * t) + c.phase + localBend;
        const shift = q * amp * Math.cos(theta);
        dispX += c.dirX * shift;
        dispZ += c.dirZ * shift;
      }

      const p0x = worldX - dispX;
      const p0z = worldZ - dispZ;

      for (let i = 0; i < waves.components.length; i++) {
        const c = waves.components[i];
        if (!c || c.amplitude <= 1e-5 || c.wavelength <= 1e-3) continue;
        const k = (Math.PI * 2) / c.wavelength;
        const perpX = -c.dirZ;
        const perpZ = c.dirX;
        const along = c.dirX * p0x + c.dirZ * p0z;
        const across = perpX * p0x + perpZ * p0z;
        const cellX = along * k * 0.16 - t * c.speed * k * 0.08 + i * 3.7;
        const cellY = across * k * 0.34 + i * 5.3;
        const localBend = (waveNoise(cellX * 1.15, cellY * 1.15) - 0.5) * 3.4
          + (waveNoise(cellX * 0.52 + 9.1, cellY * 0.52 + 4.3) - 0.5) * 2.2;
        const groupEnv = 0.28 + 1.22 * waveNoise(cellX, cellY);
        const amp = Math.min(c.amplitude * depthDamp * groupEnv, maxAmp);
        const theta = k * (along - c.speed * t) + c.phase + localBend;
        h += amp * (Math.exp(Math.sin(theta) - 1) - 0.48) * 1.45;
      }
      for (const imp of waves.impulses) {
        const age = t - imp.startTime;
        if (age < 0) continue;
        const r = Math.hypot(worldX - imp.origin[0], worldZ - imp.origin[2]);
        const wl = Math.max(1, imp.wavelength);
        const front = imp.speed * age;
        const sigma = Math.max(wl * 0.85, 3 + 0.14 * front);
        const delta = r - front;
        if (Math.abs(delta) > 3.5 * sigma) continue;
        const env = imp.amplitude * impShoal * Math.exp(-imp.damping * r) / Math.sqrt(1 + r / Math.max(3, wl * 0.5))
          * Math.exp(-(delta * delta) / (2 * sigma * sigma));
        h += env * Math.cos(((Math.PI * 2) / wl) * delta);
      }
      return h;
    },
    dispose() {
      waveTable.dispose();
    },
  };
}

export type WaveFieldController = ReturnType<typeof createWaveField>;
