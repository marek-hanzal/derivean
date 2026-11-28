import { wgslFn } from "three/tsl";

// Physically-based human ocular response to solar luminance (Spencer et al. 1995 / Ritschel et al. 2009):
// - Circular core bloom, Stiles-Holladay veiling glare, non-harmonic ciliary micro-fibres, and chromatic lenticular halo.
// - Depth-, cloud-, and fog-occluded 5-tap Vogel-disk visibility probe over the 0.53° solar disc.
// - Physiological high-Sun staring response: progressive blinding whiteout veil, soft upper/lower eyelid squint vignette
//   with vertical eyelash diffraction shimmer, and a fading complementary retinal afterimage (photobleaching scotoma)
//   that persists on the retina for several seconds after looking away.
// sunScreen:   xy = sun UV [0..1], z = cos(angle to camForward), w = glareStrength (0 at night/eclipse/plain).
// ocularState: x = squint [0..1], y = retinal bleach [0..0.85], zw = retinal afterimage UV [0..1].
export const solarGlareNode = wgslFn(`
fn solarGlare(
  baseColor: vec3f,
  at: vec2f,
  depthTex: texture_depth_2d,
  cloudTex: texture_2d<f32>,
  fogTex: texture_2d<f32>,
  linear: sampler,
  fullSize: vec2f,
  sunScreen: vec4f,
  ocularState: vec4f,
  sunColor: vec3f,
  aspect: f32,
  hasClouds: f32,
  hasFog: f32
) -> vec3f {
  let strength = sunScreen.w;
  let hasBleach = ocularState.y > 0.002;
  let wantGlare = strength > 0.001 && sunScreen.z > 0.25;
  if (!wantGlare && !hasBleach) { return baseColor; }

  var color = baseColor;
  var squintVis = 0.0;
  var rSun = 9.0;

  if (wantGlare) {
    // Smooth continuous fade as the Sun moves past the viewport border (no hard pop when leaving screen!).
    let outEdge = max(max(-sunScreen.xy, sunScreen.xy - vec2f(1.0)), vec2f(0.0));
    let offScreen = length(vec2f(outEdge.x * aspect, outEdge.y));
    let edgeFade = smoothstep(0.38, 0.0, offScreen);
    let delta = vec2f((at.x - sunScreen.x) * aspect, at.y - sunScreen.y);
    rSun = length(delta);
    let needSquint = ocularState.x > 0.002;

    if (edgeFade > 0.001 && (rSun <= 1.25 || needSquint)) {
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
      if (rawVis > 0.001) {
        let vis = smoothstep(0.0, 1.0, rawVis) * edgeFade;
        squintVis = ocularState.x * vis;

        // Preserve true solar chromaticity at sunset/sunrise instead of desaturating to grey-white.
        let sunPeak = max(max(sunColor.r, sunColor.g), max(sunColor.b, 1e-4));
        let sunChroma = sunColor / sunPeak;
        let tint = mix(vec3f(1.0, 0.96, 0.88), sunChroma, 0.65);
        let viewAlign = smoothstep(0.28, 0.90, sunScreen.z);
        let glareScale = vis * strength * viewAlign;

        var glareRgb = vec3f(0.0);
        if (rSun <= 1.25) {
          let angle = atan2(delta.y, delta.x);
          // 1. Smooth circular incandescent solar core bloom (wraps gently over cliff edges & skylines).
          let coreBloom = exp(-rSun * 22.0) * 2.15 + exp(-rSun * 6.5) * 0.44;
          // 2. Stiles-Holladay veiling luminance: isotropic ~1/(r^2 + c) corneal/retinal scatter.
          let veiling = (0.015 / (rSun * rSun + 0.015)) * smoothstep(1.22, 0.04, rSun) * 0.36;
          // 3. Irregular human ciliary micro-corona (coprime prime frequencies 23/37/61/89 -> hair-thin non-symmetric
          //    eye-lens filaments tightly hugging the blinding core only when staring near the Sun).
          let directStare = smoothstep(0.68, 0.98, sunScreen.z);
          let f1 = sin(angle * 23.0 + 0.7) * 0.34 + sin(angle * 37.0 - 1.9) * 0.28;
          let f2 = sin(angle * 61.0 + 2.4) * 0.22 + sin(angle * 89.0 - 0.5) * 0.16;
          let fibres = clamp(0.5 + 0.5 * (f1 + f2), 0.0, 1.0);
          let microCorona = exp(-rSun * 24.0) * (fibres * fibres) * 0.18 * directStare;
          // 4. Subtle chromatic lenticular halo from radial eye-lens collagen fibres.
          let haloR = exp(-pow((rSun - 0.078) / 0.024, 2.0));
          let haloG = exp(-pow((rSun - 0.068) / 0.021, 2.0));
          let haloB = exp(-pow((rSun - 0.058) / 0.018, 2.0));
          let lenticular = vec3f(haloR, haloG, haloB) * (0.045 * smoothstep(0.55, 0.96, sunScreen.z));
          glareRgb = (tint * (coreBloom + veiling + microCorona) + tint * lenticular) * glareScale;
        }

        if (squintVis > 0.002) {
          // 5. Progressive blinding whiteout veil when staring directly into a high unoccluded Sun.
          let dazzle = (exp(-rSun * 4.0) * 1.85 + exp(-rSun * 1.35) * 0.42) * squintVis * glareScale;
          // 6. Vertical eyelash diffraction shimmer (horizontal eyelashes diffract point sunlight vertically).
          let lashX = exp(-pow(delta.x / 0.024, 2.0));
          let lashY = exp(-abs(delta.y) * 5.0) * smoothstep(0.01, 0.05, abs(delta.y));
          let lashFibre = 0.65 + 0.35 * sin(delta.x * 260.0 + delta.y * 18.0);
          let lashes = lashX * lashY * lashFibre * 0.44 * squintVis * glareScale;
          glareRgb += tint * (dazzle + lashes);

          // 7. Soft anatomical upper & lower eyelid squint vignette (silky curved peripheral narrowing).
          let dyEdge = abs(at.y - 0.5) * 2.0;
          let arch = dyEdge + 0.14 * pow((at.x - 0.5) * 2.0, 2.0);
          let lidMask = smoothstep(0.64 - 0.24 * squintVis, 1.04 - 0.16 * squintVis, arch);
          color *= 1.0 - lidMask * squintVis * 0.72;
        }

        color += glareRgb;
      }
    }
  }

  // 8. Fading complementary retinal afterimage (photobleaching scotoma): hidden inside the active blinding core,
  //    then floats fixed on the retina for several seconds after looking away as cone photopigment regenerates.
  if (hasBleach) {
    let afterVis = ocularState.y * (1.0 - 0.85 * squintVis) * smoothstep(0.03, 0.14, rSun);
    let rRet = length(vec2f((at.x - ocularState.z) * aspect, at.y - ocularState.w));
    if (afterVis > 0.002 && rRet < 0.14) {
      let coreBleach = exp(-pow(rRet / 0.026, 2.0));
      let ringBleach = exp(-pow((rRet - 0.038) / 0.015, 2.0));
      let atten = 1.0 - coreBleach * afterVis * 0.58;
      let compTint = mix(vec3f(1.0), vec3f(0.84, 0.72, 1.12), coreBleach * afterVis * 0.65);
      let ringTint = mix(vec3f(1.0), vec3f(0.76, 1.06, 1.04), ringBleach * afterVis * 0.35);
      color = color * atten * compTint * ringTint;
      // Subtle complementary dark-adaptation glow ("eigengrau") so the spot stays visible even on shadowed ground.
      color += vec3f(0.016, 0.007, 0.028) * coreBleach * afterVis + vec3f(0.005, 0.018, 0.017) * ringBleach * afterVis;
    }
  }

  return color;
}
`);
