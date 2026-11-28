import {
  ClampToEdgeWrapping, HalfFloatType, LinearFilter, NodeMaterial, QuadMesh, RenderTarget, RepeatWrapping, type WebGPURenderer,
} from "three/webgpu";
import { Fn, abs, cos, sin, uv, vec3, vec4 } from "three/tsl";
import { skyRadiance } from "../fn/radiance";
import type { SkyNodes } from "../type/SkyNodes";

export const SkyLutWidth = 128;
export const SkyLutHeight = 64;

// Precomputed Hillaire-2020-style horizon-dense Sky-View Radiance LUT (128x64 RGBA16F, ~0.015 ms GPU).
// Replaces per-pixel analytic `skyRadiance` (80+ transcendental ops) in terrain aerial perspective, water
// reflections, volumetric clouds, and sky background with a single L1-cached hardware bilinear texture lookup.
// Elevation uses a signed-quadratic map `lat = sign(s) * s^2 * (pi/2)` so half of all vertical texels cluster
// within +-22.5 deg of the horizon where twilight, Belt of Venus, and orbital limb gradients are sharpest.
export function createSkyLut(sky: SkyNodes) {
  const target = new RenderTarget(SkyLutWidth, SkyLutHeight, {
    type: HalfFloatType,
    depthBuffer: false,
    generateMipmaps: false,
  });
  target.texture.minFilter = LinearFilter;
  target.texture.magFilter = LinearFilter;
  target.texture.wrapS = RepeatWrapping;
  target.texture.wrapT = ClampToEdgeWrapping;

  const material = new NodeMaterial();
  material.fragmentNode = Fn(() => {
    const at = uv();
    const phi = at.x.sub(0.5).mul(Math.PI * 2);
    const s = at.y.mul(2).sub(1);
    const lat = s.mul(abs(s)).mul(Math.PI * 0.5);
    const cosLat = cos(lat);
    const dir = vec3(cosLat.mul(cos(phi)), sin(lat), cosLat.mul(sin(phi)));
    return vec4(skyRadiance(sky, dir), 1);
  })();

  const quad = new QuadMesh(material);
  const lastSig = new Int32Array(22);
  const nextSig = new Int32Array(22);
  let initialized = false;

  return {
    texture: target.texture,
    update(renderer: WebGPURenderer) {
      // Zero-allocation quantized numeric signature skips redundant LUT renders when sky state is still.
      const s = sky.skySun.value;
      const m = sky.skyMoon.value;
      const h = sky.skyHorizon.value;
      const z = sky.skyZenith.value;
      const g = sky.skyGlow.value;
      const hz = sky.airHaze.value;
      nextSig[0] = Math.round(s.x * 2000);
      nextSig[1] = Math.round(s.y * 2000);
      nextSig[2] = Math.round(s.z * 2000);
      nextSig[3] = Math.round(m.x * 1000);
      nextSig[4] = Math.round(m.y * 1000);
      nextSig[5] = Math.round(m.z * 1000);
      nextSig[6] = Math.round(h.r * 4000);
      nextSig[7] = Math.round(h.g * 4000);
      nextSig[8] = Math.round(h.b * 4000);
      nextSig[9] = Math.round(z.r * 4000);
      nextSig[10] = Math.round(z.g * 4000);
      nextSig[11] = Math.round(z.b * 4000);
      nextSig[12] = Math.round(g.r * 2000);
      nextSig[13] = Math.round(g.g * 2000);
      nextSig[14] = Math.round(g.b * 2000);
      nextSig[15] = Math.round(hz.x * 1e5);
      nextSig[16] = Math.round(hz.z * 500);
      nextSig[17] = Math.round(sky.eyeAltitude.value * 0.5);
      nextSig[18] = Math.round(sky.solarEclipse.value * 500);
      nextSig[19] = Math.round(sky.moonState.value.x * 200);
      nextSig[20] = Math.round(sky.moonState.value.y * 200);
      nextSig[21] = Math.round(sky.plain.value);
      let changed = !initialized;
      if (!changed) {
        for (let i = 0; i < 22; i++) {
          if (nextSig[i] !== lastSig[i]) { changed = true; break; }
        }
      }
      if (!changed) return;
      initialized = true;
      lastSig.set(nextSig);
      const prev = renderer.getRenderTarget();
      renderer.setRenderTarget(target);
      quad.render(renderer);
      renderer.setRenderTarget(prev);
    },
    dispose() {
      target.dispose();
      material.dispose();
    },
  };
}

export type SkyLut = ReturnType<typeof createSkyLut>;
