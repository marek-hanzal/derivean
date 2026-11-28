// Cohesive GTAO + 1-bounce SSGI WGSL node suite (~370 lines): shares one reversed-depth reconstruction
// contract across the half-res horizon integrator, edge-stopping cross-bilateral filter, and full-res upsample.
import { wgslFn } from "three/tsl";

// Half-resolution linear view-space depth extraction (r32float): converts reversed Float32 depth ONCE per frame
// at exact 2x full-res pixel centers so GTAO, GTAO blur, cloud resolve, cloud march, and volumetric fog all read
// one L2-resident 4 MB buffer with zero redundant perspective divisions and zero averaging across cliff edges.
export const linearHalfDepthNode = wgslFn(`
fn linearHalfDepth(
  px: vec2f,
  depthTex: texture_depth_2d,
  fullSize: vec2f,
  near: f32,
  far: f32,
) -> vec4f {
  let maxPix = max(vec2i(fullSize) - vec2i(1), vec2i(0));
  let cPix = clamp(vec2i(floor(px)) * 2, vec2i(0), maxPix);
  let d = textureLoad(depthTex, cPix, 0);
  let zLin = select((near * far) / max(d * (far - near) + near, 1e-6), far, d <= 1e-7);
  return vec4f(zLin, 0.0, 0.0, 1.0);
}
`);

// Half-resolution Ground-Truth Ambient Occlusion (GTAO, Jimenez et al. 2016) coupled with 1-bounce
// Horizon-Based Screen-Space Global Illumination (SSGI / HBIL, Mayaux 2018) reading the shared L2-hot
// half-res linear depth pyramid (`halfDepthTex`, r32float) and HDR scene radiance buffer.
//
// Invariant: every view-space position reconstructed from `halfDepthTex` at `hPix` uses its exact underlying
// full-res pixel center `(vec2f(min(hPix * 2, maxFull)) + 0.5) * invFull`, eliminating grazing-angle zebra striping.
export const gtaoSsgiNode = wgslFn(`
fn gtaoSsgi(
  halfDepthTex: texture_2d<f32>,
  sceneTex: texture_2d<f32>,
  linear: sampler,
  far: f32,
  lens: vec2f,
  fullSize: vec2f,
  halfSize: vec2f,
  px: vec2f,
  refLum: f32,
) -> vec4f {
  let maxFull = max(vec2i(fullSize) - vec2i(1), vec2i(0));
  let maxHalf = max(vec2i(halfSize) - vec2i(1), vec2i(0));
  let invFull = 1.0 / max(fullSize, vec2f(1.0));
  let skyGate = far * 0.99;

  let hPix = clamp(vec2i(floor(px)), vec2i(0), maxHalf);
  let zC = textureLoad(halfDepthTex, hPix, 0).x;
  if (zC >= skyGate || zC > 850.0) { return vec4f(0.0, 0.0, 0.0, 1.0); }

  let cUv = (vec2f(min(hPix * 2, maxFull)) + 0.5) * invFull;
  let pC = vec3f((cUv.x * 2.0 - 1.0) * lens.x * zC, (1.0 - cUv.y * 2.0) * lens.y * zC, -zC);

  // Edge-preserving view-space normal reconstruction using exact underlying full-res pixel centers of 4 half-res neighbors.
  let hPixL = clamp(hPix + vec2i(-1, 0), vec2i(0), maxHalf);
  let hPixR = clamp(hPix + vec2i( 1, 0), vec2i(0), maxHalf);
  let hPixU = clamp(hPix + vec2i( 0,-1), vec2i(0), maxHalf);
  let hPixD = clamp(hPix + vec2i( 0, 1), vec2i(0), maxHalf);

  let rawZL = textureLoad(halfDepthTex, hPixL, 0).x;
  let rawZR = textureLoad(halfDepthTex, hPixR, 0).x;
  let rawZU = textureLoad(halfDepthTex, hPixU, 0).x;
  let rawZD = textureLoad(halfDepthTex, hPixD, 0).x;

  let zL = select(zC, rawZL, rawZL < skyGate);
  let zR = select(zC, rawZR, rawZR < skyGate);
  let zU = select(zC, rawZU, rawZU < skyGate);
  let zD = select(zC, rawZD, rawZD < skyGate);

  let uvL = (vec2f(min(hPixL * 2, maxFull)) + 0.5) * invFull;
  let uvR = (vec2f(min(hPixR * 2, maxFull)) + 0.5) * invFull;
  let uvU = (vec2f(min(hPixU * 2, maxFull)) + 0.5) * invFull;
  let uvD = (vec2f(min(hPixD * 2, maxFull)) + 0.5) * invFull;

  let pL = vec3f((uvL.x * 2.0 - 1.0) * lens.x * zL, (1.0 - uvL.y * 2.0) * lens.y * zL, -zL);
  let pR = vec3f((uvR.x * 2.0 - 1.0) * lens.x * zR, (1.0 - uvR.y * 2.0) * lens.y * zR, -zR);
  let pU = vec3f((uvU.x * 2.0 - 1.0) * lens.x * zU, (1.0 - uvU.y * 2.0) * lens.y * zU, -zU);
  let pD = vec3f((uvD.x * 2.0 - 1.0) * lens.x * zD, (1.0 - uvD.y * 2.0) * lens.y * zD, -zD);

  let dx = select(pC - pL, pR - pC, abs(zR - zC) < abs(zC - zL));
  let dy = select(pC - pD, pU - pC, abs(zU - zC) < abs(zC - zD));
  let rawN = cross(dx, dy);
  let nLenSq = dot(rawN, rawN);
  if (nLenSq < 1e-12) { return vec4f(0.0, 0.0, 0.0, 1.0); }
  var N = rawN * inverseSqrt(nLenSq);
  let V = normalize(-pC);
  if (dot(N, V) < 0.0) { N = -N; }

  // Multi-scale world radius projected into half-res texels (0.5x fullSize.y -> max 14 half-res texels = 28 full px).
  let worldRadius = clamp(zC * 0.12, 0.70, 12.0);
  let projScaleHalf = (0.5 * halfSize.y) / max(lens.y * zC, 1e-4);
  let screenRadiusHalf = clamp(worldRadius * projScaleHalf, 1.5, 14.0);

  // Pure static spatial Interleaved Gradient Noise (no per-frame temporal jitter on an unaccumulated pass,
  // eliminating 60 Hz AO/SSGI shadow flickering on terrain from both ground and air!).
  let ign = fract(52.9829189 * fract(dot(px, vec2f(0.06711056, 0.00583715))));
  let stepNoise = fract(ign * 7.13 + 0.37);

  var visibility = 0.0;
  var giAccum = vec3f(0.0);

  // 2 IGN-rotated horizon slices x 2 directions x 3 steps = 12 L2-hot half-res linear depth taps.
  for (var slice = 0; slice < 2; slice++) {
    let phi = (f32(slice) + ign) * (3.14159265 * 0.5);
    let omega = vec2f(cos(phi), sin(phi));

    // Project view normal N onto the slice plane spanned by view ray V and slice screen direction.
    let dirV = vec3f(omega.x, -omega.y, 0.0);
    let orthoDir = dirV - V * dot(dirV, V);
    let orthoLenSq = dot(orthoDir, orthoDir);
    if (orthoLenSq < 1e-8) { continue; }
    let orthoUnit = orthoDir * inverseSqrt(orthoLenSq);
    let axis = normalize(cross(V, orthoUnit));
    let projN = N - axis * dot(N, axis);
    let projNLen = max(length(projN), 1e-4);
    let cosGamma = clamp(dot(projN / projNLen, V), -1.0, 1.0);
    let signGamma = select(-1.0, 1.0, dot(projN, orthoUnit) >= 0.0);
    let gamma = signGamma * acos(cosGamma);

    var h1 = -1.0;
    var h2 = -1.0;

    for (var side = 0; side < 2; side++) {
      let sgn = select(-1.0, 1.0, side == 1);
      var maxCos = -1.0;
      var prevSin = 0.05;

      for (var stepIdx = 0; stepIdx < 3; stepIdx++) {
        let t = (f32(stepIdx) + 0.35 + 0.65 * stepNoise) * (1.0 / 3.0);
        let hOff = omega * (sgn * max(1.0, t * t * screenRadiusHalf));
        let sHPix = vec2i(round(vec2f(hPix) + hOff));
        if (any(sHPix < vec2i(0)) || any(sHPix > maxHalf)) { continue; }

        let zS = textureLoad(halfDepthTex, sHPix, 0).x;
        if (zS >= skyGate) { continue; }
        let sUv = (vec2f(min(sHPix * 2, maxFull)) + 0.5) * invFull;
        let pS = vec3f((sUv.x * 2.0 - 1.0) * lens.x * zS, (1.0 - sUv.y * 2.0) * lens.y * zS, -zS);
        let delta = pS - pC;
        let dist2 = dot(delta, delta);
        if (dist2 < 1e-4) { continue; }
        let dist = sqrt(dist2);

        // Flat-plane self-occlusion rejection: ignore micro-jitter within ~3.5 deg of tangent plane.
        let elevSin = dot(delta, N) / dist;
        if (elevSin <= 0.06) { continue; }

        let falloff = clamp((worldRadius - dist) / (worldRadius * 0.78), 0.0, 1.0);
        if (falloff <= 0.0) { continue; }

        let horizonCos = dot(delta, V) / dist;
        let weightedCos = mix(-1.0, horizonCos, falloff);
        if (weightedCos > maxCos) {
          let deltaSin = max(0.0, elevSin - prevSin);
          if (deltaSin > 0.02) {
            // Exposure-aware SSGI clamp prevents magma/flashlight pixels from blowing out snow under 4x night exposure.
            let bounceCap = max(refLum * 4.5, 0.35);
            let bounceCol = min(textureSampleLevel(sceneTex, linear, sUv, 0.0).rgb, vec3f(bounceCap));
            giAccum += bounceCol * deltaSin * falloff * falloff;
            prevSin = elevSin;
          }
          maxCos = weightedCos;
        }
      }

      if (side == 0) { h1 = maxCos; } else { h2 = maxCos; }
    }

    // Analytic GTAO cosine-weighted hemisphere integral (Jimenez et al. 2016).
    let a1 = gamma + max(-acos(clamp(h1, -1.0, 1.0)) - gamma, -1.5707963);
    let a2 = gamma + min( acos(clamp(h2, -1.0, 1.0)) - gamma,  1.5707963);
    let sinG = sin(gamma);
    let cosG = cos(gamma);
    let i1 = -cos(2.0 * a1 - gamma) + cosG + 2.0 * a1 * sinG;
    let i2 = -cos(2.0 * a2 - gamma) + cosG + 2.0 * a2 * sinG;
    visibility += projNLen * 0.25 * (i1 + i2);
  }

  let distFade = 1.0 - smoothstep(320.0, 820.0, zC);
  let ao = mix(1.0, clamp(visibility * 0.5, 0.24, 1.0), distFade);
  let gi = giAccum * (0.28 * distFade);
  return vec4f(gi, ao);
}
`);

// Edge-preserving 3x3 cross-bilateral filter at half resolution reading shared L2-hot half-res linear depth:
// cleanly erases static spatial IGN dither while keeping voxel & cliff edges razor sharp.
export const gtaoBlurNode = wgslFn(`
fn gtaoBlur(
  at: vec2f,
  rawTex: texture_2d<f32>,
  halfDepthTex: texture_2d<f32>,
  linear: sampler,
  far: f32,
  halfSize: vec2f,
  texel: vec2f,
) -> vec4f {
  let maxHalf = max(vec2i(halfSize) - vec2i(1), vec2i(0));
  let skyGate = far * 0.99;
  let hPix = clamp(vec2i(floor(at * halfSize)), vec2i(0), maxHalf);
  let zLin = textureLoad(halfDepthTex, hPix, 0).x;
  if (zLin >= skyGate || zLin > 850.0) { return vec4f(0.0, 0.0, 0.0, 1.0); }
  let zC = log2(zLin);

  var sum = textureSampleLevel(rawTex, linear, at, 0.0);
  var wSum = 1.0;
  for (var oy = -1; oy <= 1; oy++) {
    for (var ox = -1; ox <= 1; ox++) {
      if (ox == 0 && oy == 0) { continue; }
      let nHPix = clamp(hPix + vec2i(ox, oy), vec2i(0), maxHalf);
      let uvS = clamp(at + vec2f(f32(ox), f32(oy)) * texel, vec2f(0.0), vec2f(1.0));
      let zSLin = textureLoad(halfDepthTex, nHPix, 0).x;
      let zS = select(zC + 10.0, log2(max(zSLin, 0.01)), zSLin < skyGate);
      let dz = abs(zS - zC);
      let spatial = select(0.55, 0.78, ox == 0 || oy == 0);
      let w = spatial * exp(-dz * dz * 140.0);
      sum += textureSampleLevel(rawTex, linear, uvS, 0.0) * w;
      wSum += w;
    }
  }
  return sum / max(wSum, 1e-5);
}
`);

// Applies filtered half-res GTAO (with Jimenez 2016 multi-bounce energy compensation) + 1-bounce SSGI
// to a full-resolution HDR scene pixel, leaving sky/space and far-haze pixels 100% untouched.
// Reads the exact shared `halfDepthTex` that produced `gtaoTex` at pixel center `min(hS * 2, maxPix)`
// so full-res bilateral weights always own the exact same underlying texel for both even and odd sizes (DREV-042).
export const gtaoApplyNode = wgslFn(`
fn gtaoApply(
  color: vec3f,
  at: vec2f,
  gtaoTex: texture_2d<f32>,
  depthTex: texture_depth_2d,
  halfDepthTex: texture_2d<f32>,
  near: f32,
  far: f32,
  fullSize: vec2f,
  aoSize: vec2f,
  plain: f32,
  refLum: f32,
) -> vec3f {
  let maxPix = max(vec2i(fullSize) - vec2i(1), vec2i(0));
  let maxHalf = max(vec2i(aoSize) - vec2i(1), vec2i(0));
  let dC = textureLoad(depthTex, clamp(vec2i(at * fullSize), vec2i(0), maxPix), 0);
  if (dC <= 1e-7) { return color; }
  let zLin = (near * far) / max(dC * (far - near) + near, 1e-6);
  if (zLin > 850.0) { return color; }
  let zC = log2(zLin);

  // Half-res sample hS owns full-res pixel min(hS * 2, maxPix): map full-res pixel center (at * fullSize - 0.5)
  // onto half-res lattice coordinates (fullPx * 0.5) so even pixels sit directly on hS and odd pixels sit midway.
  let place = (at * fullSize - 0.5) * 0.5;
  let corner = floor(place);
  let part = place - corner;
  var acc = vec4f(0.0);
  var total = 0.0;
  for (var j = 0; j < 2; j++) {
    for (var i = 0; i < 2; i++) {
      let off = vec2f(f32(i), f32(j));
      let hS = clamp(vec2i(corner) + vec2i(i, j), vec2i(0), maxHalf);
      let zSLin = textureLoad(halfDepthTex, hS, 0).x;
      let zS = select(log2(max(zSLin, 0.01)), zC + 10.0, zSLin >= far * 0.99);
      let share = mix(1.0 - part, part, off);
      let w = share.x * share.y / (abs(zS - zC) * 18.0 + 0.002);
      acc += textureLoad(gtaoTex, hS, 0) * w;
      total += w;
    }
  }
  let res = acc / max(total, 1e-5);
  let ao = clamp(res.a, 0.24, 1.0);
  let gi = res.rgb;

  // Exposure-invariant albedo proxy & Jimenez (2016) Multi-Bounce AO: stays accurate across noon, sunset & moonlit snow!
  let lum = max(dot(color, vec3f(0.2126, 0.7152, 0.0722)), 1e-5);
  let refSafe = max(refLum, 0.004);
  let albedoProxy = clamp(color / max(refSafe, lum * 1.05), vec3f(0.08), vec3f(0.88));
  let a = 2.0404 * albedoProxy - 0.3324;
  let b = -4.7951 * albedoProxy + 0.6417;
  let c = 2.7552 * albedoProxy + 0.6903;
  let mbAO = max(vec3f(ao), ((ao * a + b) * ao + c) * ao);

  // Direct sunlight stays crisp while shadowed faces & valleys take physical GTAO + energy-conserving SSGI bounce.
  let directShare = smoothstep(refSafe * 0.45, refSafe * 1.35, lum) * 0.48;
  let aoFactor = mix(mbAO, vec3f(1.0), directShare);
  let giStrength = select(0.28, 0.08, plain > 0.5) * (1.0 - ao * 0.45);
  return color * aoFactor + gi * albedoProxy * giStrength;
}
`);

// Combined GTAO+SSGI & volumetric cloud bilateral upsample reading the exact shared `halfDepthTex` that
// generated both `gtaoTex` and `cloudTex` (eliminating 2*i vs 2*i+1 texel-ownership mismatch and blocking
// background sky clouds from bleeding onto 1-pixel opaque foreground silhouettes; DREV-042).
// Returns vec4f(sceneWithClouds.rgb, cloudAlpha).
export const gtaoCloudApplyNode = wgslFn(`
fn gtaoCloudApply(
  color: vec3f,
  at: vec2f,
  gtaoTex: texture_2d<f32>,
  cloudTex: texture_2d<f32>,
  depthTex: texture_depth_2d,
  halfDepthTex: texture_2d<f32>,
  near: f32,
  far: f32,
  fullSize: vec2f,
  halfSize: vec2f,
  overSpread: f32,
  plain: f32,
  refLum: f32,
) -> vec4f {
  let maxPix = max(vec2i(fullSize) - vec2i(1), vec2i(0));
  let maxHalf = max(vec2i(halfSize) - vec2i(1), vec2i(0));
  let dC = textureLoad(depthTex, clamp(vec2i(at * fullSize), vec2i(0), maxPix), 0);
  let isSky = dC <= 1e-7;
  let zLin = select((near * far) / max(dC * (far - near) + near, 1e-6), far, isSky);
  let zC = log2(max(zLin, 0.01));
  let wantAo = !isSky && zLin <= 850.0;

  let place = (at * fullSize - 0.5) * 0.5;
  let corner = floor(place);
  let part = place - corner;
  var aoAcc = vec4f(0.0);
  var aoTot = 0.0;
  var clAcc = vec4f(0.0);
  var clTot = 0.0;
  for (var j = 0; j < 2; j++) {
    for (var i = 0; i < 2; i++) {
      let off = vec2f(f32(i), f32(j));
      let hS = clamp(vec2i(corner) + vec2i(i, j), vec2i(0), maxHalf);
      let zSLin = textureLoad(halfDepthTex, hS, 0).x;
      let isSkyS = zSLin >= far * 0.99;
      let zS = log2(max(zSLin, 0.01));
      let share = mix(1.0 - part, part, off);
      let wBase = share.x * share.y;
      let dz = abs(zS - zC);
      if (wantAo) {
        let zSAo = select(zS, zC + 10.0, isSkyS);
        let wAo = wBase / (abs(zSAo - zC) * 18.0 + 0.002);
        aoAcc += textureLoad(gtaoTex, hS, 0) * wAo;
        aoTot += wAo;
      }
      // Reject background half-res cloud samples marched behind an opaque foreground silhouette pixel.
      let behindFg = !isSky && (zSLin > zLin * 1.25);
      let wCl = select(wBase / (dz * overSpread + 0.0005), 0.0, behindFg);
      clAcc += textureLoad(cloudTex, hS, 0) * wCl;
      clTot += wCl;
    }
  }

  var shaded = color;
  if (wantAo) {
    let res = aoAcc / max(aoTot, 1e-5);
    let ao = clamp(res.a, 0.24, 1.0);
    let gi = res.rgb;
    let lum = max(dot(color, vec3f(0.2126, 0.7152, 0.0722)), 1e-5);
    let refSafe = max(refLum, 0.004);
    let albedoProxy = clamp(color / max(refSafe, lum * 1.05), vec3f(0.08), vec3f(0.88));
    let a = 2.0404 * albedoProxy - 0.3324;
    let b = -4.7951 * albedoProxy + 0.6417;
    let c = 2.7552 * albedoProxy + 0.6903;
    let mbAO = max(vec3f(ao), ((ao * a + b) * ao + c) * ao);
    let directShare = smoothstep(refSafe * 0.45, refSafe * 1.35, lum) * 0.48;
    let aoFactor = mix(mbAO, vec3f(1.0), directShare);
    let giStrength = select(0.28, 0.08, plain > 0.5) * (1.0 - ao * 0.45);
    shaded = color * aoFactor + gi * albedoProxy * giStrength;
  }

  let over = select(vec4f(0.0, 0.0, 0.0, 1.0), clAcc / max(clTot, 1e-6), clTot > 1e-5);
  return vec4f(shaded * over.a + over.rgb, over.a);
}
`);
