// Cohesive physically-based underwater, waterline & bidirectional transition-blur WGSL node (~282 lines):
// - Per-pixel 3D near-plane waterline using the exact same `evalOceanSurfaceY(..., shoreInfo)` as the
//   3D ocean mesh (eliminating any two-layer split / "seeing under the skirt" on beaches and open sea!).
// - Smart bidirectional partial-screen transition blur (8-tap IGN Vogel-disk): blurs the rising submerged
//   half as you dive in (~0.55 s focus recovery) and smoothly sheets water off your eyes when emerging
//   back into air (~0.85 s clear), melting the near-plane waterline seam with zero cartoon lens droplets!
// - Local C++ water-chemistry Beer-Lambert visibility & volume tint, soft optical caustics, and god-rays.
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
// blurMeta:  x = diveBlur (0..1 entering water), y = emergeBlur (0..1 emerging into air), z = aspect, w = 0.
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
  px: vec2f
) -> vec3f {
  let waterMode = waterMeta.w;
  let diveBlur = blurMeta.x;
  let emergeBlur = blurMeta.y;
  let aspect = max(blurMeta.z, 0.5);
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

  let sunElev = max(sunDir.y, 0.0);
  let sunUnder = normalize(vec3f(sunDir.x * 0.75, max(sunElev, 0.24), sunDir.z * 0.75));
  let lightVis = smoothstep(0.0, 0.14, sunDir.y);
  let auStr = auroraUnder.w;
  let auCol = auroraUnder.rgb * auStr;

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

  // 1. Soft optical caustics projected across submerged seabed, cliffs & boulders (never onto water ceiling).
  var shaded = baseWater;
  if (isSolid && hitDist < 42.0 && (lightVis > 0.01 || auStr > 0.02)) {
    let hitDepth = max(0.0, localWaterY - hitWorld.y);
    if (hitDepth > 0.25 && hitDepth < 22.0) {
      let cFade = exp(-hitDepth * 0.12) * (1.0 - smoothstep(16.0, 42.0, hitDist)) * smoothstep(0.25, 0.55, hitDepth);
      if (lightVis > 0.01) {
        let cUv = hitWorld.xz + sunUnder.xz * (hitDepth / max(sunUnder.y, 0.30));
        let web = uwCausticWeb(cUv, t);
        shaded += baseWater * sunColor * (web * cFade * lightVis * 0.42);
      }
      if (auStr > 0.02) {
        let auWeb = uwCausticWeb(hitWorld.xz * 0.85, t * 0.85 + 2.3);
        shaded += baseWater * auCol * (auWeb * cFade * 0.36);
      }
    }
  }

  // 2. Volumetric underwater crepuscular god-rays (16-step IGN raymarch — 33% faster with smooth parallel shafts).
  var godRays = vec3f(0.0);
  if ((lightVis > 0.01 || auStr > 0.02) && pxDepth < 55.0) {
    let marchEnd = min(hitDist, 28.0);
    let ds = marchEnd / 16.0;
    let cosSun = dot(rayDir, sunUnder);
    let g = 0.58;
    let hg = (1.0 - g * g) / pow(max(0.12, 1.0 + g * g - 2.0 * g * cosSun), 1.5);
    let antiSuppress = smoothstep(-0.82, -0.15, cosSun);
    let upBias = smoothstep(-0.62, 0.28, rayDir.y);
    let phaseGain = (0.14 + hg * 0.22) * antiSuppress * (0.25 + 0.75 * upBias);
    let auPhase = (0.22 + 0.55 * clamp(rayDir.y * 0.5 + 0.5, 0.0, 1.0)) * (0.30 + 0.70 * upBias);

    var sunAccum = vec3f(0.0);
    var auAccum = vec3f(0.0);
    for (var i = 0; i < 16; i++) {
      let s = (f32(i) + ign) * ds;
      let p = eyeWorld + rayDir * s;
      let dBelow = max(0.0, localWaterY - p.y);
      if (dBelow > 34.0) { continue; }
      let depthSoft = exp(-dBelow * 0.105);
      let nearFade = smoothstep(0.35, 2.2, s);
      let atten = exp(-waterAbsorb * (dBelow * 0.68 + s * 0.60)) * depthSoft * nearFade;
      if (lightVis > 0.01) {
        let surfXZ = p.xz + sunUnder.xz * (dBelow / max(sunUnder.y, 0.38));
        sunAccum += atten * (uwBeamPattern(surfXZ, t) * ds);
      }
      if (auStr > 0.02) {
        let auXZ = p.xz + vec2f(0.08, 0.08) * dBelow;
        auAccum += atten * (uwBeamPattern(auXZ * 0.92, t * 0.78 + 3.7) * ds);
      }
    }
    let shaftTint = mix(vec3f(0.24, 0.90, 0.96), vec3f(0.84, 0.98, 1.0), 0.42);
    godRays = sunAccum * sunColor * shaftTint * (phaseGain * lightVis * 0.085)
            + auAccum * auCol * (auPhase * 0.080);
  }

  // 3. Physical Beer-Lambert spectral underwater visibility & volume tint from local C++ water chemistry!
  let depthLight = exp(-waterAbsorb * (pxDepth * 0.48));
  let ambientSea = skyLight * 0.50 + sunColor * (sunElev * 0.44 + 0.06) + auCol * 0.45;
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
