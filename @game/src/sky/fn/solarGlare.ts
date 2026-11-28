import { wgslFn } from "three/tsl";

// Physically-based human ocular response to solar luminance (Spencer et al. 1995 / Ritschel et al. 2009):
// - Circular core bloom, Stiles-Holladay veiling glare, non-harmonic ciliary micro-fibres, and chromatic lenticular halo.
// - Depth-, cloud-, and fog-occluded 5-tap Vogel-disk visibility probe over the 0.53° solar disc.
// - Physiological high-Sun staring response: progressive blinding whiteout veil, anatomical upper/lower eyelid squint
//   (applied AFTER glare so eyelids physically shadow the top/bottom of vision) with vertical eyelash diffraction, and
//   a 6-spot multi-dot retinal photobleaching pool with "flight of colors" decay so repeated glances leave multiple
//   independent floating afterimage dots on the retina.
// sunScreen:   xy = sun UV [0..1], z = cos(angle to camForward), w = glareStrength (0 at night/eclipse/plain).
// ocularState: x = squint [0..1], y = max retinal bleach across pool [0..1], zw = unused.
// bleach0..5:  xy = retinal UV [0..1], z = strength [0..1], w = age in seconds.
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
  bleach0: vec4f,
  bleach1: vec4f,
  bleach2: vec4f,
  bleach3: vec4f,
  bleach4: vec4f,
  bleach5: vec4f,
  sunColor: vec3f,
  aspect: f32,
  hasClouds: f32,
  hasFog: f32
) -> vec3f {
  let strength = sunScreen.w;
  let hasBleach = ocularState.y > 0.002;
  let hasSquint = ocularState.x > 0.002;
  let wantGlare = strength > 0.001 && sunScreen.z > 0.25;
  if (!wantGlare && !hasBleach && !hasSquint) { return baseColor; }

  var color = baseColor;
  var squintVis = 0.0;
  var sunVis = 0.0;
  var glareScale = 0.0;
  var probedSun = false;
  var rSun = 9.0;

  if (wantGlare) {
    // Smooth continuous fade as the Sun moves past the viewport border (no hard pop when leaving screen!).
    let outEdge = max(max(-sunScreen.xy, sunScreen.xy - vec2f(1.0)), vec2f(0.0));
    let offScreen = length(vec2f(outEdge.x * aspect, outEdge.y));
    let edgeFade = smoothstep(0.38, 0.0, offScreen);
    let delta = vec2f((at.x - sunScreen.x) * aspect, at.y - sunScreen.y);
    rSun = length(delta);

    if (edgeFade > 0.001 && (rSun <= 1.25 || hasSquint)) {
      probedSun = true;
      // 5-tap Gaussian-weighted Vogel-disk visibility test over the 0.53° solar disc (uniform across screen -> L1 hit).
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
        sunVis = smoothstep(0.0, 1.0, rawVis);
        squintVis = ocularState.x * vis;

        // Preserve true solar chromaticity at sunset/sunrise instead of desaturating to grey-white.
        let sunPeak = max(max(sunColor.r, sunColor.g), max(sunColor.b, 1e-4));
        let sunChroma = sunColor / sunPeak;
        let tint = mix(vec3f(1.0, 0.96, 0.88), sunChroma, 0.65);
        let viewAlign = smoothstep(0.28, 0.90, sunScreen.z);
        glareScale = vis * strength * viewAlign;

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
          let dazzle = (exp(-rSun * 3.6) * 2.1 + exp(-rSun * 1.25) * 0.48) * squintVis * glareScale;
          // 6. Vertical eyelash diffraction streaks (horizontal eyelashes diffract point sunlight vertically!).
          let lashX = exp(-pow(delta.x / 0.022, 2.0));
          let lashY = exp(-abs(delta.y) * 4.2) * smoothstep(0.008, 0.045, abs(delta.y));
          let lashFibre = 0.55 + 0.45 * sin(delta.x * 290.0 + delta.y * 14.0);
          let lashes = lashX * lashY * lashFibre * 0.68 * squintVis * glareScale;
          glareRgb += tint * (dazzle + lashes);
        }

        color += glareRgb;
      }
    }
  }

  // 7. Anatomical upper & lower squinting eyelids: evaluated OUTSIDE wantGlare so looking away lets the lids slide
  //    all the way smoothly open past the top/bottom viewport edges (innerEdge 0.28 -> 1.22, zero abrupt pop!).
  //    While still facing the Sun on-screen, terrain/cloud occlusion (sunVis) suppresses false squinting behind cliffs.
  if (hasSquint) {
    let facingGate = select(0.0, smoothstep(0.84, 0.92, sunScreen.z), probedSun);
    let lidSquint = ocularState.x * mix(1.0, sunVis, facingGate);
    if (lidSquint > 0.002) {
      let dyEdge = abs(at.y - 0.5) * 2.0;
      let arch = dyEdge + 0.18 * pow((at.x - 0.5) * 2.0, 2.0);
      let innerEdge = mix(1.22, 0.28, lidSquint);
      let outerEdge = mix(1.42, 0.78, lidSquint);
      let lidMask = smoothstep(innerEdge, outerEdge, arch);
      let lidOpacity = smoothstep(0.0, 0.22, lidSquint) * (0.45 + 0.50 * lidSquint);
      let lidDark = 1.0 - lidMask * lidOpacity;
      let backlitEdge = lidMask * (1.0 - lidMask) * 4.0 * squintVis;
      color = color * lidDark + vec3f(0.055, 0.016, 0.006) * backlitEdge * glareScale;
    }
  }

  // 8. Multi-spot retinal photobleaching afterimages (6 independent dots, "flight of colors" recovery):
  //    Each glance at the bright Sun stamps an independent spot on your retina that floats with your gaze and
  //    evolves from dark violet-magenta + cyan rim -> indigo-teal -> faint dark green over ~7 seconds!
  if (hasBleach) {
    var spots = array<vec4f, 6>(bleach0, bleach1, bleach2, bleach3, bleach4, bleach5);
    var totalAtten = 1.0;
    var totalTint = vec3f(1.0);
    var eigenGlow = vec3f(0.0);
    let sunMask = smoothstep(0.025, 0.11, rSun);
    for (var k = 0; k < 6; k++) {
      let sp = spots[k];
      if (sp.z <= 0.003) { continue; }
      let rRet = length(vec2f((at.x - sp.x) * aspect, at.y - sp.y));
      if (rRet >= 0.13) { continue; }
      let spotVis = sp.z * (1.0 - 0.65 * squintVis) * sunMask;
      if (spotVis <= 0.002) { continue; }
      let agePhase = clamp(sp.w / 4.5, 0.0, 1.0);
      let coreBleach = exp(-pow(rRet / 0.024, 2.0));
      let ringBleach = exp(-pow((rRet - 0.036) / 0.014, 2.0));
      // Flight of colors: fresh violet-magenta core -> mid indigo-teal -> late dark emerald-slate.
      let coreHue = mix(vec3f(0.76, 0.56, 1.18), vec3f(0.62, 0.96, 0.90), agePhase);
      let ringHue = mix(vec3f(0.68, 1.14, 1.12), vec3f(0.78, 1.08, 0.82), agePhase);
      let eigenCore = mix(vec3f(0.024, 0.008, 0.040), vec3f(0.006, 0.022, 0.018), agePhase);
      let eigenRing = mix(vec3f(0.006, 0.026, 0.024), vec3f(0.005, 0.016, 0.010), agePhase);
      totalAtten *= 1.0 - coreBleach * spotVis * 0.72;
      totalTint *= mix(vec3f(1.0), coreHue, coreBleach * spotVis * 0.78) * mix(vec3f(1.0), ringHue, ringBleach * spotVis * 0.45);
      eigenGlow += eigenCore * (coreBleach * spotVis) + eigenRing * (ringBleach * spotVis);
    }
    color = color * max(totalAtten, 0.18) * totalTint + eigenGlow;
  }

  return color;
}
`);
