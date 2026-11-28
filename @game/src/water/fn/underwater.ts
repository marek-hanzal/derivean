// Cohesive physically-based underwater, waterline & bidirectional transition-blur WGSL node (~345 lines):
// - Per-pixel 3D near-plane waterline using the exact same `evalOceanSurfaceY(..., shoreInfo)` as the
//   3D ocean mesh (eliminating any two-layer split / "seeing under the skirt" on beaches and open sea!).
// - Smart bidirectional partial-screen transition blur (8-tap IGN Vogel-disk): blurs the rising submerged
//   half as you dive in (~0.55 s focus recovery) and smoothly sheets water off your eyes when emerging
//   back into air (~0.85 s clear), melting the near-plane waterline seam with zero cartoon lens droplets!
// - Local C++ water-chemistry Beer-Lambert visibility & volume tint, Snell-refracted caustics, and
//   terrain- & cloud-shadowed volumetric god-rays anchored to the real overhead light source.
import { wgsl, wgslFn } from "three/tsl";
import { waveHeightHelpers } from "./waveSurface";

const underwaterHelpers = wgsl(`
fn uwHash2(p: vec2f) -> vec2f {
  let k = vec2f(dot(p, vec2f(127.1, 311.7)), dot(p, vec2f(269.5, 183.3)));
  return fract(sin(k) * 43758.5453);
}

// Soft optical wave-interference caustics: curved silky sunlight ribbons focused by overhead ripples.
fn uwCausticWeb(uv: vec2f, t: f32) -> f32 {
  var p = uv * 1.12;
  var acc = 0.0;
  var amp = 0.55;
  let rot = mat2x2f(0.80, -0.60, 0.60, 0.80);
  for (var i = 0; i < 3; i++) {
    let fi = f32(i);
    let drift = vec2f(t * (0.42 + fi * 0.14), -t * (0.31 - fi * 0.11));
    let w = sin(p.x + cos(p.y * 1.15 + drift.x) * 1.55 + drift.y)
          + cos(p.y + sin(p.x * 1.08 - drift.y) * 1.55 - drift.x);
    acc += exp(-abs(w) * 2.5) * amp;
    p = (rot * p) * 1.48 + vec2f(w * 0.40, -w * 0.34);
    amp *= 0.58;
  }
  return pow(clamp(acc, 0.0, 1.35), 1.85) * 0.68;
}

fn uwSmoothNoise(p: vec2f) -> f32 {
  let i = floor(p);
  let f = fract(p);
  let u = f * f * (3.0 - 2.0 * f);
  let a = uwHash2(i).x;
  let b = uwHash2(i + vec2f(1.0, 0.0)).x;
  let c = uwHash2(i + vec2f(0.0, 1.0)).x;
  let d = uwHash2(i + vec2f(1.0, 1.0)).x;
  return mix(mix(a, b, u.x), mix(c, d, u.x), u.y);
}

// Isotropic warped wave-lens pockets at water surface point xz (parallel shafts, zero crossing X-grid).
fn uwBeamPattern(xz: vec2f, t: f32) -> f32 {
  let drift = vec2f(t * 0.22, -t * 0.16);
  let warp = vec2f(
    uwSmoothNoise(xz * 0.24 + drift),
    uwSmoothNoise(xz * 0.24 - drift + vec2f(13.7, 5.9))
  ) * 1.35;
  let n1 = uwSmoothNoise(xz * 0.56 + warp - drift * 1.3);
  let n2 = uwSmoothNoise(xz * 1.28 - warp * 0.55 + drift * 2.0 + vec2f(7.3, 19.1));
  let pocket = clamp(n1 * 0.66 + n2 * 0.44, 0.0, 1.0);
  return pow(smoothstep(0.45, 0.94, pocket), 2.1) * 1.95;
}

fn uwLeaves(towards: f32, low: f32, high: f32, at: f32) -> f32 {
  return select((low - at) / min(towards, -1e-4), (high - at) / max(towards, 1e-4), towards >= 0.0);
}

fn uwCascadeTap(
  map: texture_depth_2d, cmp: sampler_comparison, mat: mat4x4f, sq: vec4f, ray: vec4f,
  pos: vec3f, answered: f32
) -> vec2f {
  let within = step(sq.x, pos.x) * step(pos.x, sq.z) * step(sq.y, pos.z) * step(pos.z, sq.w);
  let clip = mat * vec4f(pos, 1.0);
  let held = (1.0 - smoothstep(0.92, 1.0, max(abs(clip.x), abs(clip.y)))) * step(0.0, clip.z) * step(clip.z, 1.0) * within;
  var lit = 1.0;
  if (held > 0.0) {
    let uvS = vec2f(clip.x * 0.5 + 0.5, 0.5 - clip.y * 0.5);
    let depth = clip.z + answered * ray.w;
    lit = mix(1.0, textureSampleCompareLevel(map, cmp, uvS, depth), held);
  }
  let outDist = min(uwLeaves(ray.x, sq.x, sq.z, pos.x), uwLeaves(ray.z, sq.y, sq.w, pos.z));
  return vec2f(lit, max(answered, outDist * held));
}

fn uwCloudVis(
  pos: vec3f, sunDir: vec3f,
  cloudMap0: texture_2d<f32>, cloudMap1: texture_2d<f32>, cloudSamp: sampler,
  cloudPlace0: vec4f, cloudPlace1: vec4f, cloudBeyond: f32
) -> f32 {
  if (cloudPlace1.z <= 0.0) { return 1.0; }
  let slant = 1.0 / max(sunDir.y, 0.12);
  if (cloudPlace0.z > 0.0) {
    let uv0 = (pos.xz - sunDir.xz * ((pos.y - cloudPlace0.w) * slant) - cloudPlace0.xy) / cloudPlace0.z + 0.5;
    if (all(uv0 > vec2f(0.03)) && all(uv0 < vec2f(0.97))) {
      return textureSampleLevel(cloudMap0, cloudSamp, uv0, 0.0).r;
    }
  }
  let uv1 = (pos.xz - sunDir.xz * ((pos.y - cloudPlace1.w) * slant) - cloudPlace1.xy) / cloudPlace1.z + 0.5;
  if (all(uv1 > vec2f(0.03)) && all(uv1 < vec2f(0.97))) {
    return textureSampleLevel(cloudMap1, cloudSamp, uv1, 0.0).r;
  }
  return cloudBeyond;
}

// Fast 8-tap IGN-rotated Vogel-disk optical defocus blur (simulates water film rushing over eyes/lens).
fn uwLensBlur(sceneTex: texture_2d<f32>, linear: sampler, at: vec2f, radiusUv: vec2f, ign: f32) -> vec3f {
  var acc = textureSampleLevel(sceneTex, linear, at, 0.0).rgb * 0.20;
  var wSum = 0.20;
  let baseAng = ign * 6.2831853;
  for (var i = 0; i < 8; i++) {
    let fi = f32(i) + 0.5;
    let r = sqrt(fi / 8.0);
    let ang = fi * 2.39996323 + baseAng;
    let off = vec2f(cos(ang), sin(ang)) * r * radiusUv;
    let w = 1.0 - 0.35 * r;
    acc += textureSampleLevel(sceneTex, linear, clamp(at + off, vec2f(0.002), vec2f(0.998)), 0.0).rgb * w;
    wSum += w;
  }
  return acc / wSum;
}
`);

// waterMeta: x = flatVoxelWaterY (or -1e9), y = eyeDepthCenter (m), z = waveTime (s),
//            w = waterMode (0 = dry/high air, 1 = ocean per-pixel 3D waterline, 2 = flat voxel pool).
// blurMeta:  x = diveBlur (0..1 entering water), y = emergeBlur (0..1 emerging into air), z = aspect,
//            w = rayGain (0..1 smooth cross-fade envelope for shafts & caustics across discrete light jumps).
export const underwaterNode = wgslFn(`
fn underwater(
  airColor: vec3f,
  waterColor: vec3f,
  sceneTex: texture_2d<f32>,
  linear: sampler,
  at: vec2f,
  depthTex: texture_depth_2d,
  fullSize: vec2f,
  near: f32,
  far: f32,
  lens: vec2f,
  camRight: vec3f,
  camUp: vec3f,
  camForward: vec3f,
  eyeWorld: vec3f,
  renderOrigin: vec3f,
  waterMeta: vec4f,
  blurMeta: vec4f,
  shoreInfo: vec4f,
  waveTex: texture_2d<f32>,
  waveMeta: vec4f,
  waveStats: vec4f,
  waterAbsorb: vec3f,
  waterScatter: vec3f,
  sunDir: vec3f,
  sunColor: vec3f,
  skyLight: vec3f,
  auroraUnder: vec4f,
  shadowMap0: texture_depth_2d,
  shadowMap1: texture_depth_2d,
  shadowMap2: texture_depth_2d,
  shadowMap3: texture_depth_2d,
  shadowCmp: sampler_comparison,
  shadowMat0: mat4x4f,
  shadowMat1: mat4x4f,
  shadowMat2: mat4x4f,
  shadowMat3: mat4x4f,
  shadowSq0: vec4f,
  shadowSq1: vec4f,
  shadowSq2: vec4f,
  shadowSq3: vec4f,
  shadowRay0: vec4f,
  shadowRay1: vec4f,
  shadowRay2: vec4f,
  shadowRay3: vec4f,
  cloudMap0: texture_2d<f32>,
  cloudMap1: texture_2d<f32>,
  cloudSamp: sampler,
  cloudPlace0: vec4f,
  cloudPlace1: vec4f,
  cloudBeyond: f32,
  px: vec2f
) -> vec3f {
  let waterMode = waterMeta.w;
  let diveBlur = blurMeta.x;
  let emergeBlur = blurMeta.y;
  let aspect = max(blurMeta.z, 0.5);
  let rayGain = clamp(blurMeta.w, 0.0, 1.0);
  let ign = fract(52.9829189 * fract(dot(px, vec2f(0.06711056, 0.00583715))));

  // Fast exit when completely dry and emerged vision has fully cleared.
  if (waterMode < 0.5 && emergeBlur <= 0.005) { return airColor; }

  // If high in air right after emerging, only apply the velvety sheeting-off water film blur!
  if (waterMode < 0.5) {
    let sheetGrad = 0.55 + 0.45 * at.y;
    let rad = vec2f(0.014 / aspect, 0.018) * (emergeBlur * sheetGrad);
    let blurred = uwLensBlur(sceneTex, linear, at, rad, ign);
    return mix(airColor, blurred, clamp(emergeBlur * 0.88, 0.0, 0.92));
  }

  let viewVec = vec3f((at.x * 2.0 - 1.0) * lens.x, (1.0 - at.y * 2.0) * lens.y, -1.0);
  let viewScale = length(viewVec);
  let rayStep = camForward + camRight * viewVec.x + camUp * viewVec.y;
  let rayDir = normalize(rayStep);
  let nearWorld = eyeWorld + rayStep * (near * 1.06);

  // Per-pixel 3D surface elevation using the EXACT same shoreInfo + wave formula as sheetSurface.
  // Fast path: when deeply submerged (> 65 cm below surface, well past the 3.3 cm near plane), every
  // screen pixel is guaranteed underwater -> skip 36 waveNoise/pixel evalOceanSurfaceY completely!
  var localWaterY = waterMeta.x;
  if (waterMode < 1.5) {
    if (waterMeta.y > 0.65) {
      localWaterY = max(eyeWorld.y + waterMeta.y, waterMeta.x);
    } else {
      let oceanY = evalOceanSurfaceY(nearWorld.xz, waveTex, waveMeta, waveStats, shoreInfo);
      localWaterY = max(oceanY, waterMeta.x);
    }
  }
  let signedDepth = localWaterY - nearWorld.y;

  // Air pixel above the curved waterline transition zone: still apply sheeting emergeBlur if just surfaced!
  if (signedDepth < -0.022) {
    if (emergeBlur > 0.005) {
      let sheetGrad = 0.55 + 0.45 * at.y;
      let rad = vec2f(0.014 / aspect, 0.018) * (emergeBlur * sheetGrad);
      let blurred = uwLensBlur(sceneTex, linear, at, rad, ign);
      return mix(airColor, blurred, clamp(emergeBlur * 0.88, 0.0, 0.92));
    }
    return airColor;
  }

  let pxDepth = max(signedDepth, 0.0);
  let t = waterMeta.z;

  let maxPix = max(vec2i(fullSize) - vec2i(1), vec2i(0));
  let cPix = clamp(vec2i(at * fullSize), vec2i(0), maxPix);
  let dC = textureLoad(depthTex, cPix, 0);
  let isSolid = dC > 1e-7;

  var hitDist = 200.0;
  if (isSolid) {
    let zLin = (near * far) / max(dC * (far - near) + near, 1e-6);
    hitDist = min(zLin * viewScale, 200.0);
  } else if (rayDir.y > 0.04) {
    hitDist = min(max(pxDepth, 0.04) / rayDir.y, 200.0);
  }
  let hitWorld = eyeWorld + rayDir * hitDist;

  // True Snell's Law refraction of sunlight entering water (n1=1 -> n2=1.333, eta=0.75):
  // refracted rays always descend steeply inside Snell's 48.6° critical cone (cosWater >= 0.661).
  let sunElev = max(sunDir.y, 0.0);
  let sinAirXZ = sunDir.xz * 0.75;
  let cosWater = sqrt(max(1.0 - dot(sinAirXZ, sinAirXZ), 0.4375));
  let sunUnder = normalize(vec3f(sinAirXZ.x, cosWater, sinAirXZ.y));
  let fSun = pow(1.0 - clamp(sunElev, 0.0, 1.0), 5.0);
  let lightVis = (1.0 - 0.96 * fSun) * smoothstep(0.01, 0.16, sunDir.y);
  let auStr = auroraUnder.w;
  let auCol = auroraUnder.rgb * auStr;

  // Direct collimated sunlight reaching the water surface right above the camera (used to modulate ambient bounce).
  var eyeSurfVis = 0.0;
  if (lightVis > 0.01) {
    let ePos = vec3f(eyeWorld.x, localWaterY + 0.15, eyeWorld.z) - renderOrigin;
    let ec0 = uwCascadeTap(shadowMap0, shadowCmp, shadowMat0, shadowSq0, shadowRay0, ePos, 0.0);
    let ec1 = uwCascadeTap(shadowMap1, shadowCmp, shadowMat1, shadowSq1, shadowRay1, ePos, ec0.y);
    let ec2 = uwCascadeTap(shadowMap2, shadowCmp, shadowMat2, shadowSq2, shadowRay2, ePos, ec1.y);
    let ec3 = uwCascadeTap(shadowMap3, shadowCmp, shadowMat3, shadowSq3, shadowRay3, ePos, ec2.y);
    let eCloud = uwCloudVis(ePos, sunDir, cloudMap0, cloudMap1, cloudSamp, cloudPlace0, cloudPlace1, cloudBeyond);
    eyeSurfVis = ec0.x * ec1.x * ec2.x * ec3.x * eCloud;
  }

  // Partial-screen optical defocus blur:
  // - Blurs the submerged half softly while diving in (diveBlur) and recovers smoothly over ~0.55 s
  // - Melts the curved air/water contact band (lineBlur) so the near-plane transition feels like real water!
  let underMask = smoothstep(-0.004, 0.005, signedDepth);
  let lineBlur = exp(-pow(signedDepth / 0.014, 2.0)) * 0.72;
  let subBlurAmt = clamp(max(diveBlur * underMask, lineBlur), 0.0, 1.0);
  var baseWater = waterColor;
  if (subBlurAmt > 0.015) {
    let bRad = vec2f(0.016 / aspect, 0.018) * subBlurAmt;
    let blurredScene = uwLensBlur(sceneTex, linear, at, bRad, ign);
    baseWater = mix(waterColor, blurredScene, subBlurAmt * 0.85);
  }

  // 1. Soft optical caustics projected across submerged seabed, cliffs & boulders (strictly terrain- & cloud-shadowed!).
  var shaded = baseWater;
  if (isSolid && hitDist < 42.0 && (lightVis > 0.01 || auStr > 0.02)) {
    let hitDepth = max(0.0, localWaterY - hitWorld.y);
    if (hitDepth > 0.25 && hitDepth < 22.0) {
      let cFade = exp(-hitDepth * 0.12) * (1.0 - smoothstep(16.0, 42.0, hitDist)) * smoothstep(0.25, 0.55, hitDepth);
      if (lightVis > 0.01) {
        let cUv = hitWorld.xz + sunUnder.xz * (hitDepth / sunUnder.y);
        let cSurf = vec3f(cUv.x, localWaterY + 0.15, cUv.y) - renderOrigin;
        let cc0 = uwCascadeTap(shadowMap0, shadowCmp, shadowMat0, shadowSq0, shadowRay0, cSurf, 0.0);
        let cc1 = uwCascadeTap(shadowMap1, shadowCmp, shadowMat1, shadowSq1, shadowRay1, cSurf, cc0.y);
        let cc2 = uwCascadeTap(shadowMap2, shadowCmp, shadowMat2, shadowSq2, shadowRay2, cSurf, cc1.y);
        let cc3 = uwCascadeTap(shadowMap3, shadowCmp, shadowMat3, shadowSq3, shadowRay3, cSurf, cc2.y);
        let cCloud = uwCloudVis(cSurf, sunDir, cloudMap0, cloudMap1, cloudSamp, cloudPlace0, cloudPlace1, cloudBeyond);
        let cDirect = cc0.x * cc1.x * cc2.x * cc3.x * smoothstep(0.14, 0.82, cCloud);
        if (cDirect > 0.01) {
          let web = uwCausticWeb(cUv, t);
          shaded += baseWater * sunColor * (web * cFade * lightVis * rayGain * cDirect * 0.42);
        }
      }
      if (auStr > 0.02) {
        let auWeb = uwCausticWeb(hitWorld.xz * 0.85, t * 0.85 + 2.3);
        shaded += baseWater * auCol * (auWeb * cFade * 0.36);
      }
    }
  }

  // 2. Volumetric underwater crepuscular god-rays (12-step IGN raymarch):
  // Uses a strongly forward-peaked Petzold-like Mie phase (g = 0.78) anchored strictly to the Snell-refracted
  // Sun direction overhead: shafts converge naturally into Snell's Window, fade smoothly away from the Sun
  // (zero horizontal wave-edge discontinuity or downward glowing shafts), and cut off behind cliffs & clouds!
  var godRays = vec3f(0.0);
  if ((lightVis > 0.01 || auStr > 0.02) && pxDepth < 55.0) {
    let marchEnd = min(hitDist, 18.0);
    let ds = marchEnd / 12.0;
    let cosSun = dot(rayDir, sunUnder);
    let g = 0.78;
    let hg = (1.0 - g * g) / pow(max(0.08, 1.0 + g * g - 2.0 * g * cosSun), 1.5);
    // Strict forward Mie cone around the refracted Sun overhead: zero shafts when looking down or away from the source.
    let fwdCone = smoothstep(0.05, 0.78, cosSun) * smoothstep(-0.18, 0.22, rayDir.y);
    let phaseGain = min(hg, 14.0) * fwdCone * 0.018;
    let auPhase = smoothstep(-0.08, 0.45, rayDir.y) * 0.055;

    var sunAccum = vec3f(0.0);
    var auAccum = vec3f(0.0);
    if (phaseGain > 0.0005 || auStr > 0.02) {
      for (var i = 0; i < 12; i++) {
        let s = (f32(i) + ign) * ds;
        let p = eyeWorld + rayDir * s;
        if (p.y >= localWaterY) { break; }
        let dBelow = localWaterY - p.y;
        if (dBelow > 28.0) { continue; }
        // Exponential path-distance decay prevents a jump in hitDist across wave edges from creating a brightness step.
        let depthSoft = exp(-dBelow * 0.13) * exp(-s * 0.14);
        let nearFade = smoothstep(0.12, 1.1, s);
        let atten = exp(-waterAbsorb * (dBelow * 0.65 + s * 0.55)) * depthSoft * nearFade;
        if (lightVis > 0.01 && phaseGain > 0.0005) {
          let surfXZ = p.xz + sunUnder.xz * (dBelow / sunUnder.y);
          let surfPos = vec3f(surfXZ.x, localWaterY + 0.15, surfXZ.y) - renderOrigin;
          let sc0 = uwCascadeTap(shadowMap0, shadowCmp, shadowMat0, shadowSq0, shadowRay0, surfPos, 0.0);
          let sc1 = uwCascadeTap(shadowMap1, shadowCmp, shadowMat1, shadowSq1, shadowRay1, surfPos, sc0.y);
          let sc2 = uwCascadeTap(shadowMap2, shadowCmp, shadowMat2, shadowSq2, shadowRay2, surfPos, sc1.y);
          let sc3 = uwCascadeTap(shadowMap3, shadowCmp, shadowMat3, shadowSq3, shadowRay3, surfPos, sc2.y);
          let sCloud = uwCloudVis(surfPos, sunDir, cloudMap0, cloudMap1, cloudSamp, cloudPlace0, cloudPlace1, cloudBeyond);
          let surfVis = sc0.x * sc1.x * sc2.x * sc3.x * smoothstep(0.14, 0.82, sCloud);
          if (surfVis > 0.01) {
            sunAccum += atten * (uwBeamPattern(surfXZ, t) * surfVis * ds);
          }
        }
        if (auStr > 0.02) {
          let auXZ = p.xz + vec2f(0.08, 0.08) * dBelow;
          auAccum += atten * (uwBeamPattern(auXZ * 0.92, t * 0.78 + 3.7) * ds);
        }
      }
    }
    let shaftTint = mix(vec3f(0.28, 0.92, 0.96), vec3f(0.88, 0.98, 1.0), 0.45);
    godRays = sunAccum * sunColor * shaftTint * (phaseGain * lightVis * rayGain)
            + auAccum * auCol * auPhase;
  }

  // 3. Physical Beer-Lambert spectral underwater visibility & volume tint from local C++ water chemistry!
  let depthLight = exp(-waterAbsorb * (pxDepth * 0.48));
  let ambientSea = skyLight * 0.50 + sunColor * (sunElev * 0.44 * (0.25 + 0.75 * eyeSurfVis) + 0.04) + auCol * 0.45;
  let waterFog = (waterScatter * 3.8 * ambientSea + auCol * vec3f(0.015, 0.048, 0.040) + vec3f(0.0005, 0.0024, 0.005)) * depthLight;

  // True clarity from chemistry: crystal clear in tropical/rocky seas (~25..42 m), murkier in clay/silt shelves!
  let horizAbsorb = waterAbsorb * vec3f(1.10, 1.35, 1.65);
  let trans = exp(-horizAbsorb * hitDist);
  let nearCeiling = !isSolid || (hitWorld.y > localWaterY - 2.6);
  let lookingUpSky = select(0.0, smoothstep(0.20, 0.62, rayDir.y), nearCeiling);
  let effectiveTrans = mix(trans, max(trans, exp(-waterAbsorb * (hitDist * 0.85))), lookingUpSky);

  let underwaterCol = shaded * effectiveTrans + waterFog * (vec3f(1.0) - effectiveTrans) + godRays;

  // Blend air half smoothly if emerging blur is active on the air side of the waterline.
  var airOut = airColor;
  let airBlurAmt = max(emergeBlur * (0.55 + 0.45 * at.y), lineBlur * 0.85);
  if (airBlurAmt > 0.015) {
    let aRad = vec2f(0.015 / aspect, 0.018) * airBlurAmt;
    let aBlur = uwLensBlur(sceneTex, linear, at, aRad, ign);
    airOut = mix(airColor, aBlur, airBlurAmt * 0.85);
  }

  var outCol = mix(airOut, underwaterCol, underMask);

  // Subtle translucent refractive waterline ripple ribbon (softer & thinner thanks to partial-screen blur).
  let menTrough = exp(-pow((signedDepth - 0.0005) / 0.0028, 2.0));
  let menGlint = exp(-pow((signedDepth + 0.0022) / 0.0016, 2.0));
  let menDark = waterFog * 0.55 + waterScatter * ambientSea;
  let menEdge = (skyLight * 0.35 + sunColor * (sunElev * 0.28 + 0.04)) * vec3f(0.62, 0.88, 0.94);
  outCol = mix(outCol, menDark, menTrough * 0.42) + menEdge * (menGlint * 0.16);
  return outCol;
}
`, [waveHeightHelpers, underwaterHelpers]);
