import { wgslFn } from "three/tsl";

// Physically-based human ocular veiling glare & ciliary corona (Stiles-Holladay / Spencer et al. 1995):
// - Projects the Sun onto screen space and evaluates a Gaussian-weighted 5-tap Vogel-disk visibility probe against
//   the reversed depth buffer (`texture_depth_2d`) so mountains, cliffs, caves, and roofs occlude
//   glare smoothly with a natural "diamond-ring" wrap as the disc crosses terrain silhouettes.
// - Clamps probe UVs inside the screen with a smooth off-screen `edgeFade` so moving the Sun across the viewport
//   border produces a silky continuous veil fade instead of discrete tap-clipping jumps.
// sunScreen: xy = sun UV [0..1], z = cos(angle to camForward), w = glareStrength (0 at night/eclipse/plain).
export const solarGlareNode = wgslFn(`
fn solarGlare(
  at: vec2f,
  depthTex: texture_depth_2d,
  cloudTex: texture_2d<f32>,
  fogTex: texture_2d<f32>,
  linear: sampler,
  fullSize: vec2f,
  sunScreen: vec4f,
  sunColor: vec3f,
  aspect: f32,
  hasClouds: f32,
  hasFog: f32
) -> vec3f {
  let strength = sunScreen.w;
  if (strength <= 0.001 || sunScreen.z <= 0.25) { return vec3f(0.0); }

  // Smooth continuous fade as the Sun moves past the viewport border (no hard pop when leaving screen!).
  let outEdge = max(max(-sunScreen.xy, sunScreen.xy - vec2f(1.0)), vec2f(0.0));
  let offScreen = length(vec2f(outEdge.x * aspect, outEdge.y));
  let edgeFade = smoothstep(0.38, 0.0, offScreen);
  if (edgeFade <= 0.001) { return vec3f(0.0); }

  // Angular offset from the Sun on screen (aspect-corrected); early-out before touching depth outside glare cone.
  let delta = vec2f((at.x - sunScreen.x) * aspect, at.y - sunScreen.y);
  let r = length(delta);
  if (r > 1.25) { return vec3f(0.0); }

  // 5-tap Gaussian-weighted Vogel-disk visibility test over the 0.53° solar disc (uniform across screen -> L1 hit).
  // Samples terrain depth AND cloud transmittance AT the Sun's disc (never at the current pixel!), so clouds passing
  // in front of the Sun smoothly dim the glare while foreground clouds elsewhere never carve holes in the halo.
  let maxPix = max(vec2i(fullSize) - vec2i(1), vec2i(0));
  let probeCenter = clamp(sunScreen.xy, vec2f(0.003), vec2f(0.997));
  let discStep = vec2f(0.009 / max(aspect, 0.5), 0.009);
  var taps = array<vec3f, 5>(
    vec3f( 0.000,  0.000, 1.00),
    vec3f( 0.560,  0.220, 0.75),
    vec3f(-0.460,  0.480, 0.75),
    vec3f(-0.380, -0.540, 0.75),
    vec3f( 0.520, -0.380, 0.75)
  );
  var openW = 0.0;
  let totalW = 4.00;
  for (var i = 0; i < 5; i++) {
    let sUv = clamp(probeCenter + taps[i].xy * discStep, vec2f(0.001), vec2f(0.999));
    let d = textureLoad(depthTex, clamp(vec2i(sUv * fullSize), vec2i(0), maxPix), 0);
    if (d <= 1e-7) {
      var cTrans = 1.0;
      if (hasClouds > 0.5) {
        cTrans = clamp(textureSampleLevel(cloudTex, linear, sUv, 0.0).a, 0.0, 1.0);
      }
      openW += taps[i].z * cTrans;
    }
  }
  var fogTrans = 1.0;
  if (hasFog > 0.5) {
    fogTrans = clamp(textureSampleLevel(fogTex, linear, probeCenter, 0.0).a, 0.0, 1.0);
  }
  let rawVis = (openW / totalW) * fogTrans;
  if (rawVis <= 0.001) { return vec3f(0.0); }
  // Smooth optical response: soft partial-disc roll-off without harsh staircase pops on mountain/voxel rims.
  let vis = smoothstep(0.0, 1.0, rawVis) * edgeFade;

  let angle = atan2(delta.y, delta.x);

  // 1. Smooth circular incandescent solar core bloom (wraps gently over cliff edges & skylines).
  let coreBloom = exp(-r * 22.0) * 2.15 + exp(-r * 6.5) * 0.44;
  // 2. Stiles-Holladay veiling luminance: isotropic ~1/(r^2 + c) corneal/retinal scatter.
  let veiling = (0.015 / (r * r + 0.015)) * smoothstep(1.22, 0.04, r) * 0.36;
  // 3. Irregular human ciliary micro-corona (coprime prime frequencies 23/37/61/89 -> hair-thin non-symmetric
  //    eye-lens filaments tightly hugging the blinding core only when staring near the Sun; no camera-blade star!).
  let directStare = smoothstep(0.68, 0.98, sunScreen.z);
  let f1 = sin(angle * 23.0 + 0.7) * 0.34 + sin(angle * 37.0 - 1.9) * 0.28;
  let f2 = sin(angle * 61.0 + 2.4) * 0.22 + sin(angle * 89.0 - 0.5) * 0.16;
  let fibres = clamp(0.5 + 0.5 * (f1 + f2), 0.0, 1.0);
  let microCorona = exp(-r * 24.0) * (fibres * fibres) * 0.18 * directStare;
  // 4. Subtle chromatic lenticular halo from radial eye-lens collagen fibres (red diffracts slightly wider than blue).
  let haloR = exp(-pow((r - 0.078) / 0.024, 2.0));
  let haloG = exp(-pow((r - 0.068) / 0.021, 2.0));
  let haloB = exp(-pow((r - 0.058) / 0.018, 2.0));
  let lenticular = vec3f(haloR, haloG, haloB) * (0.045 * smoothstep(0.55, 0.96, sunScreen.z));

  // Fade glare smoothly as the Sun moves off-axis.
  let viewAlign = smoothstep(0.28, 0.90, sunScreen.z);
  let glareScale = vis * strength * viewAlign;
  // Preserve true solar chromaticity at sunset/sunrise instead of desaturating to grey-white.
  let sunPeak = max(max(sunColor.r, sunColor.g), max(sunColor.b, 1e-4));
  let sunChroma = sunColor / sunPeak;
  let tint = mix(vec3f(1.0, 0.96, 0.88), sunChroma, 0.65);
  return (tint * (coreBloom + veiling + microCorona) + tint * lenticular) * glareScale;
}
`);
