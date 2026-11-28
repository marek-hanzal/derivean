// Optimized physically-driven 0.25x volumetric boundary-layer fog & crepuscular god-rays pass (~160 lines):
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
  depthTex: texture_depth_2d,
  fullSize: vec2f,
  near: f32,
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

  let pxFull = clamp(vec2i(floor(at * fullSize)), vec2i(0), vec2i(fullSize) - vec2i(1));
  let stored = textureLoad(depthTex, pxFull, 0);
  let isSky = stored <= 1e-7;
  let viewZ = select((near * far) / max(near + stored * (far - near), 1e-6), maxRange, isSky);
  let sceneDist = select(viewZ * rayLen, maxRange * 0.85, isSky);
  let marchEnd = min(sceneDist, maxRange);
  if (marchEnd <= 2.5) { return vec4f(0.0, 0.0, 0.0, 1.0); }

  // Hoist Henyey-Greenstein Mie forward scattering & hemisphere ambient ONCE per ray.
  let cosSun = dot(direction, sunDir);
  let dFwd = max(0.008, 1.5184 - 1.44 * cosSun);
  let dBrd = max(0.02, 1.0676 - 0.52 * cosSun);
  let phaseFwd = 0.0383245 / (dFwd * sqrt(dFwd));
  let phaseBrd = 0.0741985 / (dBrd * sqrt(dBrd));
  let miePhase = min(mix(phaseBrd, phaseFwd, 0.65), 1.45);

  let sunLuma = sunLight.r + sunLight.g + sunLight.b;
  let directFactor = smoothstep(-0.02, 0.03, sunDir.y) * smoothstep(0.002, 0.04, sunLuma);
  let sunActive = directFactor > 0.005;
  let hasValley = valleySigma > 1e-6;
  if (!hasValley && !sunActive) { return vec4f(0.0, 0.0, 0.0, 1.0); }

  // Calibrated Mie gain: full daytime sunbeams + delicate silver-blue lunar mist under Full Moon (never whiteout!).
  let dayShare = smoothstep(-0.02, 0.08, skySunY);
  let directGain = mix(0.28, 0.82, dayShare);
  let directCol = sunLight * (miePhase * directGain) * fogTint.rgb;
  let horizSky = mix(skyAnti, skySide, cosSun * 0.5 + 0.5);
  let flashGlow = vec3f(0.68, 0.84, 1.35) * (fogTint.w * 0.35);
  // Radiance-matched ambient (E / pi = 0.31831) so dense overcast/twilight fog seamlessly converges to airVeil.
  let ambCol = (mix(horizSky, skyAmbient, 0.48) * 0.31831 + flashGlow) * fogTint.rgb + auroraUnder.rgb * (auroraUnder.w * 0.035);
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

  // Distance-adaptive quadratic step budget (7 steps close-up, up to 12 across 3.4 km valleys).
  let steps = select(select(12, 9, marchEnd < 650.0), 7, marchEnd < 160.0);
  let invSteps = 1.0 / f32(steps);
  let invValleyH = 1.0 / valleyScaleH;

  var inScatter = vec3f(0.0);
  var transmittance = 1.0;
  var tPrev = 1.5;

  for (var i = 0; i < 12; i++) {
    if (i >= steps || transmittance < 0.03) { break; }
    let fNext = f32(i + 1) * invSteps;
    let tNext = 1.5 + (marchEnd - 1.5) * (fNext * fNext);
    let dt = max(tNext - tPrev, 0.1);
    let t = tPrev + dt * dither;
    tPrev = tNext;

    let pScr = camRender + direction * t;
    let pY = pScr.y + dirHorizSq * (t * t);

    var sigmaValley = 0.0;
    if (hasValley) {
      let baseV = valleySigma * exp(-max(pY - floorY, 0.0) * invValleyH);
      if (baseV > 2e-6) {
        let wisp = textureSampleLevel(shapes, repeatSamp, vec3f(pScr.x, pY, pScr.z) * (1.0 / 950.0) + fogDrift.xyz, 0.0).g;
        sigmaValley = baseV * (0.58 + 0.84 * wisp);
      }
    }
    let sigmaAir = airSigma * exp(-max(pY - airSea, 0.0) * (1.0 / 1400.0));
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
    let skyOpen = mix(1.0, 0.78 + 0.22 * vis, directFactor);
    let valleyLit = ambCol * skyOpen + directCol * (vis * directFactor);
    let stepIn = valleyLit * valleyScat + directCol * (airShaft * 0.85);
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
  depthTex: texture_depth_2d,
  linear: sampler,
  near: f32,
  far: f32,
  fullSize: vec2f,
  texel: vec2f
) -> vec4f {
  let maxPx = vec2i(fullSize) - vec2i(1);
  let cPx = clamp(vec2i(floor(at * fullSize)), vec2i(0), maxPx);
  let cStored = textureLoad(depthTex, cPx, 0);
  let cSky = cStored <= 1e-7;
  let cZ = select((near * far) / max(near + cStored * (far - near), 1e-6), far, cSky);
  let cLog = log2(max(cZ, 0.05));

  var sum = textureSampleLevel(rawTex, linear, at, 0.0);
  var wSum = 1.0;
  for (var oy = -1; oy <= 1; oy++) {
    for (var ox = -1; ox <= 1; ox++) {
      if (ox == 0 && oy == 0) { continue; }
      let uvN = clamp(at + vec2f(f32(ox), f32(oy)) * (texel * 1.15), vec2f(0.0), vec2f(1.0));
      let nPx = clamp(vec2i(floor(uvN * fullSize)), vec2i(0), maxPx);
      let nStored = textureLoad(depthTex, nPx, 0);
      let nSky = nStored <= 1e-7;
      let nZ = select((near * far) / max(near + nStored * (far - near), 1e-6), far, nSky);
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
