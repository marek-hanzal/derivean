// Optimized physically-driven 0.25x volumetric boundary-layer fog & crepuscular god-rays pass (~272 lines):
// - Pre-projects the view ray into all 3 orthographic shadow cascades & both cloud shadow maps ONCE per pixel
//   (turning 12 per-step mat4 multiplies into single vec3 FMAs!).
// - Marches up to 12 quadratically spaced jittered steps through curved-Earth render space.
// - Combines height-stratified valley/radiation/rain fog (3D wind-drifted wisps) with shadowed Mie god-rays.
// - 5-tap depth-aware cross-bilateral filter erases dither noise while keeping foreground silhouettes razor-sharp.
import { wgslFn } from "three/tsl";

export const volumetricFogNode = wgslFn(`
fn volumetricFog(
  at: vec2f,
  direction: vec3f,
  rayLen: f32,
  camRender: vec3f,
  halfDepthTex: texture_2d<f32>,
  halfSize: vec2f,
  far: f32,
  dither: f32,
  sphereRadius: f32,
  airSea: f32,
  fogParams: vec4f,
  fogDrift: vec4f,
  fogTint: vec4f,
  sunDir: vec3f,
  skySunY: f32,
  sunLight: vec3f,
  skyAmbient: vec3f,
  skySide: vec3f,
  skyAnti: vec3f,
  skyGlow: vec3f,
  auroraUnder: vec4f,
  shapes: texture_3d<f32>,
  repeatSamp: sampler,
  shadowMap1: texture_depth_2d,
  shadowMap2: texture_depth_2d,
  shadowMap3: texture_depth_2d,
  shadowCmp: sampler_comparison,
  shadowMat1: mat4x4f,
  shadowMat2: mat4x4f,
  shadowMat3: mat4x4f,
  shadowSq1: vec4f,
  shadowSq2: vec4f,
  shadowSq3: vec4f,
  shadowRay1: vec4f,
  shadowRay2: vec4f,
  shadowRay3: vec4f,
  cloudMap0: texture_2d<f32>,
  cloudMap1: texture_2d<f32>,
  cloudSamp: sampler,
  cloudPlace0: vec4f,
  cloudPlace1: vec4f,
  cloudBeyond: f32
) -> vec4f {
  let valleySigma = fogParams.x;
  let valleyScaleH = max(fogParams.y, 20.0);
  let airSigma = fogParams.z;
  let floorY = fogParams.w;
  let maxRange = fogDrift.w;
  if (valleySigma + airSigma <= 1e-7) { return vec4f(0.0, 0.0, 0.0, 1.0); }

  let hPx = clamp(vec2i(floor(at * halfSize)), vec2i(0), max(vec2i(halfSize) - vec2i(1), vec2i(0)));
  let zLin = textureLoad(halfDepthTex, hPx, 0).x;
  let isSky = zLin >= far * 0.99;
  let viewZ = select(zLin, maxRange, isSky);
  let sceneDist = select(viewZ * rayLen, maxRange * 0.85, isSky);
  let marchEnd = min(sceneDist, maxRange);
  if (marchEnd <= 2.5) { return vec4f(0.0, 0.0, 0.0, 1.0); }

  // Hoist dual-lobe Henyey-Greenstein Mie forward scattering (sharp crepuscular shaft + wide velvety valley glow).
  let cosSun = dot(direction, sunDir);
  let dFwd = max(0.005, 1.6084 - 1.56 * cosSun);   // g = 0.78 forward Mie shaft
  let dBrd = max(0.02, 1.1296 - 0.72 * cosSun);    // g = 0.36 wide sunlit mist glow
  let phaseFwd = 0.031161 / (dFwd * sqrt(dFwd));
  let phaseBrd = 0.069264 / (dBrd * sqrt(dBrd));
  let miePhase = min(mix(phaseBrd, phaseFwd, 0.62), 1.95);

  let sunLuma = sunLight.r + sunLight.g + sunLight.b;
  let directFactor = smoothstep(-0.02, 0.03, sunDir.y) * smoothstep(0.002, 0.04, sunLuma);
  let sunActive = directFactor > 0.005;
  let hasValley = valleySigma > 1e-6;
  if (!hasValley && !sunActive) { return vec4f(0.0, 0.0, 0.0, 1.0); }

  // Calibrated Mie gain: vivid sunlit/crimson mountain mist + delicate silver-blue lunar mist under Full Moon.
  let dayShare = smoothstep(-0.02, 0.08, skySunY);
  let directGain = mix(0.32, 0.96, dayShare);
  let directCol = sunLight * (miePhase * directGain) * fogTint.rgb;
  // Grazing sunrise/sunset horizon afterglow (skyGlow) warms exposed upper mist wisps even when the Sun sits
  // right on/behind a distant mountain ridge, contrasting richly against cool shadowed valleys!
  let twilightMist = smoothstep(-0.075, -0.005, skySunY) * smoothstep(0.14, 0.015, skySunY);
  let glowLobe = pow(max(cosSun * 0.5 + 0.5, 0.0), 3.0) * 0.42 + pow(max(cosSun, 0.0), 6.0) * 0.65;
  let twilightGlowCol = skyGlow * (twilightMist * glowLobe * 0.55) * fogTint.rgb;
  let horizSky = mix(skyAnti, skySide, cosSun * 0.5 + 0.5);
  let flashGlow = vec3f(0.68, 0.84, 1.35) * (fogTint.w * 0.35);
  // Radiance-matched ambient (E / pi = 0.31831) so dense overcast/twilight fog seamlessly converges to airVeil.
  let ambBase = (mix(horizSky, skyAmbient, 0.48) * 0.31831 + flashGlow) * fogTint.rgb;
  let auroraCol = auroraUnder.rgb * auroraUnder.w;
  let inv2R = select(0.0, 0.5 / sphereRadius, sphereRadius > 1000.0);
  let dirHorizSq = dot(direction.xz, direction.xz) * inv2R;
  let useClouds = cloudPlace1.z > 0.0 && sunDir.y > 0.01;
  let sunSlant = 1.0 / max(sunDir.y, 0.12);

  // Pre-project ray origin & direction into all 3 shadow cascades and both cloud maps ONCE outside the loop!
  // Inside the loop, shadow coordinates reduce from full mat4*vec4 multiplies to a single vec3 FMA.
  let sBase1 = (shadowMat1 * vec4f(camRender, 1.0)).xyz;
  let sStep1 = (shadowMat1 * vec4f(direction, 0.0)).xyz;
  let sBase2 = (shadowMat2 * vec4f(camRender, 1.0)).xyz;
  let sStep2 = (shadowMat2 * vec4f(direction, 0.0)).xyz;
  let sBase3 = (shadowMat3 * vec4f(camRender, 1.0)).xyz;
  let sStep3 = (shadowMat3 * vec4f(direction, 0.0)).xyz;

  let invC0 = 1.0 / max(cloudPlace0.z, 1.0);
  let invC1 = 1.0 / max(cloudPlace1.z, 1.0);
  let cShiftDir = direction.xz - sunDir.xz * (direction.y * sunSlant);
  let cBase0 = (camRender.xz - sunDir.xz * ((camRender.y - cloudPlace0.w) * sunSlant) - cloudPlace0.xy) * invC0 + 0.5;
  let cStep0 = cShiftDir * invC0;
  let cBase1 = (camRender.xz - sunDir.xz * ((camRender.y - cloudPlace1.w) * sunSlant) - cloudPlace1.xy) * invC1 + 0.5;
  let cStep1 = cShiftDir * invC1;

  // Distance-adaptive quadratic step budget (8 steps close-up, up to 16 across 5.2 km mountain valleys).
  let steps = select(select(16, 12, marchEnd < 900.0), 8, marchEnd < 200.0);
  let invSteps = 1.0 / f32(steps);
  let invValleyH = 1.0 / valleyScaleH;

  var inScatter = vec3f(0.0);
  var transmittance = 1.0;
  var tPrev = 1.5;

  for (var i = 0; i < 16; i++) {
    if (i >= steps || transmittance < 0.03) { break; }
    let fNext = f32(i + 1) * invSteps;
    let tNext = 1.5 + (marchEnd - 1.5) * (fNext * fNext);
    let dt = max(tNext - tPrev, 0.1);
    let t = tPrev + dt * dither;
    tPrev = tNext;

    let pScr = camRender + direction * t;
    let pY = pScr.y + dirHorizSq * (t * t);

    var sigmaValley = 0.0;
    var wispRaw = 0.5;
    var altFrac = 0.0;
    if (hasValley) {
      let aboveFloor = max(pY - floorY, 0.0);
      let baseV = valleySigma * exp(-aboveFloor * invValleyH);
      if (baseV > 2e-6) {
        altFrac = clamp(aboveFloor / (valleyScaleH * 1.45), 0.0, 1.0);
        // 2-octave horizontally stratified billowing mist wisps (NOT a flat slab!):
        // Macro fog banks (1350 m) domain-warp fine curling wisps (380 m) so upper slopes show detached drifting ribbons
        // with clear airy pockets between them, while dense pools cling to the valley floor.
        let bank = textureSampleLevel(shapes, repeatSamp, vec3f(pScr.x * 0.00074, pY * 0.0022, pScr.z * 0.00074) + fogDrift.xyz, 0.0);
        let finePos = vec3f(
          pScr.x * 0.0026 + (bank.r - 0.5) * 0.55,
          pY * 0.0052,
          pScr.z * 0.0026 + (bank.g - 0.5) * 0.55,
        ) + fogDrift.xyz * 2.2;
        let fine = textureSampleLevel(shapes, repeatSamp, finePos, 0.0);
        wispRaw = clamp(bank.g * 0.62 + fine.r * 0.38, 0.0, 1.0);
        let floorPatch = mix(0.28, 1.85, smoothstep(0.14, 0.86, wispRaw));
        let crownTendril = mix(0.04, 2.35, smoothstep(0.30, 0.84, wispRaw));
        sigmaValley = baseV * mix(floorPatch, crownTendril, altFrac);
      }
    }
    let sigmaAir = airSigma * exp(-max(pY - airSea, 0.0) * (1.0 / 1600.0));
    if (sigmaValley + sigmaAir <= 1e-7) { continue; }

    var vis = 1.0;
    if (sunActive) {
      // Evaluate overlapping shadow cascades independently with ray-exit answered offset (matching sunlit.ts),
      // so distant mountains rendered in coarse cascades properly shadow foreground valley fog!
      var answered = 0.0;
      if (pScr.x >= shadowSq1.x && pScr.x <= shadowSq1.z && pScr.z >= shadowSq1.y && pScr.z <= shadowSq1.w) {
        let clip = sBase1 + sStep1 * t;
        let uvS = vec2f(clip.x * 0.5 + 0.5, 0.5 - clip.y * 0.5);
        if (all(uvS > vec2f(0.02)) && all(uvS < vec2f(0.98)) && clip.z > 0.0 && clip.z < 1.0) {
          vis *= textureSampleCompareLevel(shadowMap1, shadowCmp, uvS, clip.z);
          let outX = select((shadowSq1.x - pScr.x) / min(shadowRay1.x, -1e-4), (shadowSq1.z - pScr.x) / max(shadowRay1.x, 1e-4), shadowRay1.x >= 0.0);
          let outZ = select((shadowSq1.y - pScr.z) / min(shadowRay1.z, -1e-4), (shadowSq1.w - pScr.z) / max(shadowRay1.z, 1e-4), shadowRay1.z >= 0.0);
          answered = max(answered, min(outX, outZ));
        }
      }
      if (vis > 0.01 && pScr.x >= shadowSq2.x && pScr.x <= shadowSq2.z && pScr.z >= shadowSq2.y && pScr.z <= shadowSq2.w) {
        let clip = sBase2 + sStep2 * t;
        let uvS = vec2f(clip.x * 0.5 + 0.5, 0.5 - clip.y * 0.5);
        let d2 = clip.z + answered * shadowRay2.w;
        if (all(uvS > vec2f(0.02)) && all(uvS < vec2f(0.98)) && d2 > 0.0 && d2 < 1.0) {
          vis *= textureSampleCompareLevel(shadowMap2, shadowCmp, uvS, d2);
          let outX = select((shadowSq2.x - pScr.x) / min(shadowRay2.x, -1e-4), (shadowSq2.z - pScr.x) / max(shadowRay2.x, 1e-4), shadowRay2.x >= 0.0);
          let outZ = select((shadowSq2.y - pScr.z) / min(shadowRay2.z, -1e-4), (shadowSq2.w - pScr.z) / max(shadowRay2.z, 1e-4), shadowRay2.z >= 0.0);
          answered = max(answered, min(outX, outZ));
        }
      }
      if (vis > 0.01 && pScr.x >= shadowSq3.x && pScr.x <= shadowSq3.z && pScr.z >= shadowSq3.y && pScr.z <= shadowSq3.w) {
        let clip = sBase3 + sStep3 * t;
        let uvS = vec2f(clip.x * 0.5 + 0.5, 0.5 - clip.y * 0.5);
        let d3 = clip.z + answered * shadowRay3.w;
        if (all(uvS > vec2f(0.02)) && all(uvS < vec2f(0.98)) && d3 > 0.0 && d3 < 1.0) {
          vis *= textureSampleCompareLevel(shadowMap3, shadowCmp, uvS, d3);
        }
      }
      if (useClouds && vis > 0.01) {
        let uvC0 = cBase0 + cStep0 * t;
        if (cloudPlace0.z > 0.0 && all(uvC0 > vec2f(0.04)) && all(uvC0 < vec2f(0.96))) {
          vis *= textureSampleLevel(cloudMap0, cloudSamp, uvC0, 0.0).r;
        } else {
          let uvC1 = cBase1 + cStep1 * t;
          if (all(uvC1 > vec2f(0.04)) && all(uvC1 < vec2f(0.96))) {
            vis *= textureSampleLevel(cloudMap1, cloudSamp, uvC1, 0.0).r;
          } else {
            vis *= cloudBeyond;
          }
        }
      }
    } else {
      vis = 0.0;
    }

    let stepExt = exp(-sigmaValley * dt);
    let valleyScat = 1.0 - stepExt;
    let airShaft = (1.0 - exp(-sigmaAir * dt)) * (vis * directFactor);
    let skySoft = select(1.0, 1.0 - smoothstep(marchEnd * 0.55, marchEnd, t), isSky);
    // Deepen ambient in shadowed mountain valleys so sunlit golden/crimson shafts & ridge shadows pop crisply!
    let skyOpen = mix(1.0, 0.62 + 0.38 * vis, directFactor) * (0.76 + 0.24 * altFrac);
    let crownExpose = 0.25 + 0.75 * altFrac;
    let auroraMist = auroraCol * (0.085 + 0.14 * wispRaw * crownExpose);
    let twilightBounce = twilightGlowCol * (0.28 + 0.72 * vis) * crownExpose;
    let valleyLit = ambBase * skyOpen + auroraMist + twilightBounce + directCol * (vis * directFactor);
    let stepIn = valleyLit * valleyScat + (directCol * 0.92 + twilightGlowCol * 0.45) * airShaft;
    inScatter += transmittance * stepIn * skySoft;
    transmittance *= mix(1.0, stepExt, skySoft);
  }

  return vec4f(inScatter, transmittance);
}
`);

// Edge-stopping 3x3 cross-bilateral filter (log-depth + sky/solid separation) at 0.25x resolution:
// completely erases static spatial IGN dither into silky, zero-flicker volumetric mist & god-rays with crisp cliff silhouettes.
export const volumetricFogBlurNode = wgslFn(`
fn volumetricFogBlur(
  at: vec2f,
  rawTex: texture_2d<f32>,
  halfDepthTex: texture_2d<f32>,
  linear: sampler,
  far: f32,
  halfSize: vec2f,
  texel: vec2f
) -> vec4f {
  let maxHalf = max(vec2i(halfSize) - vec2i(1), vec2i(0));
  let skyGate = far * 0.99;
  let cPx = clamp(vec2i(floor(at * halfSize)), vec2i(0), maxHalf);
  let cZ = textureLoad(halfDepthTex, cPx, 0).x;
  let cSky = cZ >= skyGate;
  let cLog = log2(max(cZ, 0.05));

  var sum = textureSampleLevel(rawTex, linear, at, 0.0);
  var wSum = 1.0;
  for (var oy = -1; oy <= 1; oy++) {
    for (var ox = -1; ox <= 1; ox++) {
      if (ox == 0 && oy == 0) { continue; }
      let uvN = clamp(at + vec2f(f32(ox), f32(oy)) * (texel * 1.15), vec2f(0.0), vec2f(1.0));
      let nPx = clamp(vec2i(floor(uvN * halfSize)), vec2i(0), maxHalf);
      let nZ = textureLoad(halfDepthTex, nPx, 0).x;
      let nSky = nZ >= skyGate;
      let dLog = abs(log2(max(nZ, 0.05)) - cLog);
      let skyMismatch = select(1.0, 0.02, cSky != nSky);
      let spatial = select(0.55, 0.78, ox == 0 || oy == 0);
      let w = exp(-dLog * dLog * 14.0) * skyMismatch * spatial;
      sum += textureSampleLevel(rawTex, linear, uvN, 0.0) * w;
      wSum += w;
    }
  }
  return sum / max(wSum, 1e-5);
}
`);
