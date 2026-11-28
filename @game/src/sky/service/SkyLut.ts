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
  let lastSig = "";

  return {
    texture: target.texture,
    update(renderer: WebGPURenderer) {
      // Quantized state signature skips redundant LUT renders when sun, moon, haze, and eye altitude are still.
      const s = sky.skySun.value;
      const m = sky.skyMoon.value;
      const h = sky.skyHorizon.value;
      const z = sky.skyZenith.value;
      const g = sky.skyGlow.value;
      const hz = sky.airHaze.value;
      const sig = `${Math.round(s.x * 2000)},${Math.round(s.y * 2000)},${Math.round(s.z * 2000)},`
        + `${Math.round(m.x * 1000)},${Math.round(m.y * 1000)},${Math.round(m.z * 1000)},`
        + `${Math.round(h.r * 500)},${Math.round(h.g * 500)},${Math.round(h.b * 500)},`
        + `${Math.round(z.r * 500)},${Math.round(z.g * 500)},${Math.round(z.b * 500)},`
        + `${Math.round(g.r * 500)},${Math.round(g.g * 500)},${Math.round(g.b * 500)},`
        + `${Math.round(hz.x * 1e5)},${Math.round(hz.z * 500)},`
        + `${Math.round(sky.eyeAltitude.value * 0.5)},${Math.round(sky.solarEclipse.value * 500)},`
        + `${Math.round(sky.moonState.value.x * 200)},${Math.round(sky.moonState.value.y * 200)},${sky.plain.value}`;
      if (sig === lastSig) return;
      lastSig = sig;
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
