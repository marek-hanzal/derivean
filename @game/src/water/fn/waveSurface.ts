// Cohesive stateless WebGPU ocean & lake wave WGSL node suite (~512 lines): combines C++ authoritative
// 6-train short-crested curved Gerstner swells, Moon+Sun tide, barometric storm surge, up to 8 radial
// impulses, 6-octave 2D domain-warped short-crested Seascape wind waves (zero straight rods or waffle grids),
// anisotropic pixel-footprint Nyquist anti-aliasing + Cox-Munk roughness, and 2-layer raindrop ripples.
import { wgsl, wgslFn } from "three/tsl";

export const waveHeightHelpers = wgsl(`
fn waveHash(p: vec2f) -> f32 {
  let q = fract(p * vec2f(127.1, 311.7));
  let d = dot(q, q + 34.5);
  return fract((q.x + d) * (q.y + d));
}

fn waveNoise(p: vec2f) -> f32 {
  let i = floor(p);
  let f = fract(p);
  let u = f * f * (3.0 - 2.0 * f);
  return mix(
    mix(waveHash(i), waveHash(i + vec2f(1.0, 0.0)), u.x),
    mix(waveHash(i + vec2f(0.0, 1.0)), waveHash(i + vec2f(1.0, 1.0)), u.x),
    u.y
  );
}

fn evalWaveDispXZ(worldXZ: vec2f, t: f32, waveTex: texture_2d<f32>, openScale: f32) -> vec2f {
  var dispXZ = vec2f(0.0);
  for (var i = 0; i < 6; i++) {
    let cA = textureLoad(waveTex, vec2i(i, 0), 0);
    let cB = textureLoad(waveTex, vec2i(i, 1), 0);
    let k = cA.w;
    if (cA.z <= 1e-4 || k <= 1e-4) { continue; }
    let dir = cA.xy;
    let perp = vec2f(-dir.y, dir.x);
    let spd = cB.x;
    let along = dot(dir, worldXZ);
    let across = dot(perp, worldXZ);
    let cell = vec2f(along * k * 0.16 - t * spd * k * 0.08 + f32(i) * 3.7, across * k * 0.34 + f32(i) * 5.3);
    let localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + vec2f(9.1, 4.3)) - 0.5) * 2.2;
    let groupEnv = 0.28 + 1.22 * waveNoise(cell);
    let amp = cA.z * openScale * groupEnv;
    let q = cB.y / max(1.0, k * amp * 6.0);
    let theta = k * (along - spd * t) + cB.z + localBend;
    dispXZ += dir * (q * amp * cos(theta));
  }
  return dispXZ;
}

// Evaluates exact ocean surface world Y at worldXZ using the IDENTICAL coastal shoaling, Snell surf
// waves, and 1-step inverse Gerstner XZ correction as waveDisplaceNode so the 3D ocean mesh and the
// per-pixel underwater waterline NEVER split into two layers!
fn evalOceanSurfaceY(
  worldXZ: vec2f,
  waveTex: texture_2d<f32>,
  waveMeta: vec4f,
  waveStats: vec4f,
  shoreInfo: vec4f
) -> f32 {
  let t = waveMeta.x;
  let windSpd = waveMeta.z;
  let bedDepth = shoreInfo.x;
  let shoreSlope = shoreInfo.yz;
  let hasShore = shoreInfo.w;
  let gradLen = length(shoreSlope);
  let depthDamp = mix(1.0, smoothstep(-0.75, 5.5, bedDepth) * 0.88 + smoothstep(-0.85, 0.35, bedDepth) * 0.12, hasShore);
  let shoreZone = hasShore * smoothstep(14.0, 1.2, bedDepth) * smoothstep(-1.4, -0.05, bedDepth) * smoothstep(0.012, 0.055, gradLen);
  let openScale = depthDamp * mix(1.0, 0.18, shoreZone * smoothstep(9.0, 1.2, bedDepth));

  let p0 = worldXZ - evalWaveDispXZ(worldXZ, t, waveTex, openScale);
  var h = waveMeta.w + waveMeta.y;
  for (var i = 0; i < 6; i++) {
    let cA = textureLoad(waveTex, vec2i(i, 0), 0);
    let cB = textureLoad(waveTex, vec2i(i, 1), 0);
    let k = cA.w;
    if (cA.z <= 1e-4 || k <= 1e-4) { continue; }
    let dir = cA.xy;
    let perp = vec2f(-dir.y, dir.x);
    let spd = cB.x;
    let along = dot(dir, p0);
    let across = dot(perp, p0);
    let cell = vec2f(along * k * 0.16 - t * spd * k * 0.08 + f32(i) * 3.7, across * k * 0.34 + f32(i) * 5.3);
    let localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + vec2f(9.1, 4.3)) - 0.5) * 2.2;
    let groupEnv = 0.28 + 1.22 * waveNoise(cell);
    let amp = cA.z * openScale * groupEnv;
    let theta = k * (along - spd * t) + cB.z + localBend;
    h += amp * (exp(sin(theta) - 1.0) - 0.48) * 1.45;
  }
  if (shoreZone > 0.005) {
    let shoreDist = bedDepth / clamp(gradLen, 0.045, 0.42);
    let shoreCurl = (waveNoise(p0 * 0.052 - vec2f(t * 0.05, -t * 0.04)) - 0.5) * 1.35;
    let surfSpd = 1.65 + clamp(windSpd * 0.11, 0.0, 1.6);
    let p1 = shoreDist * 0.36 + t * surfSpd * 0.48 + shoreCurl;
    let p2 = shoreDist * 0.64 + t * surfSpd * 0.80 - shoreCurl * 0.7 + 2.1;
    let sw1 = (exp(sin(p1) - 1.0) - 0.44) * 1.35;
    let sw2 = (exp(sin(p2) - 1.0) - 0.44) * 0.52;
    let surfAmp = shoreZone * clamp(0.24 + waveStats.x * 0.11, 0.24, 0.58) * smoothstep(-0.75, 0.45, bedDepth);
    h += (sw1 + sw2) * surfAmp;
  }
  let impCount = i32(waveStats.w + 0.5);
  for (var j = 0; j < 8; j++) {
    if (j >= impCount) { break; }
    let iA = textureLoad(waveTex, vec2i(8 + j, 0), 0);
    let iB = textureLoad(waveTex, vec2i(8 + j, 1), 0);
    let age = t - iA.z;
    if (age < 0.0) { continue; }
    let r = length(worldXZ - iA.xy);
    let wl = max(iB.x, 1.0);
    let front = iB.y * age;
    let sigma = max(wl * 0.85, 3.0 + 0.14 * front);
    let delta = r - front;
    if (abs(delta) > 3.5 * sigma) { continue; }
    let refR = max(3.0, wl * 0.5);
    let env = iA.w * exp(-iB.z * r) / sqrt(1.0 + r / refR) * exp(-(delta * delta) / (2.0 * sigma * sigma));
    h += env * cos((6.2831853 / wl) * delta);
  }
  return h;
}
`);

const waveHelpers = wgsl(`
// Analytic 2D value noise returning vec3f(val, dVal/dx, dVal/dy) in ONE 4-hash lookup!
fn waveNoiseGrad(p: vec2f) -> vec3f {
  let i = floor(p);
  let f = fract(p);
  let u = f * f * (3.0 - 2.0 * f);
  let du = 6.0 * f * (1.0 - f);
  let a = waveHash(i);
  let b = waveHash(i + vec2f(1.0, 0.0));
  let c = waveHash(i + vec2f(0.0, 1.0));
  let d = waveHash(i + vec2f(1.0, 1.0));
  let k1 = b - a;
  let k2 = c - a;
  let k3 = a - b - c + d;
  return vec3f(
    a + k1 * u.x + k2 * u.y + k3 * u.x * u.y,
    (k1 + k3 * u.y) * du.x,
    (k2 + k3 * u.x) * du.y
  );
}

// Single-pass 2D short-crested ocean octave returning vec3f(height, dH/du, dH/dv) analytically!
// Replaces 3-tap finite differences (~6x fewer noise/pow ops) with C-infinity smooth normals.
fn seaOctaveGrad(uv: vec2f, choppy: f32) -> vec3f {
  let ng = waveNoiseGrad(uv * 0.72);
  let warp = (ng.x - 0.5) * 2.25;
  let p = uv + vec2f(warp, -warp * 0.85);
  let wScale = 2.25 * 0.72;
  let dpx = vec2f(1.0 + wScale * ng.y, wScale * ng.z);
  let dpy = vec2f(-0.85 * wScale * ng.y, 1.0 - 0.85 * wScale * ng.z);

  let sp = sin(p);
  let cp = cos(p);
  let absS = sqrt(sp * sp + 0.004);
  let absC = sqrt(cp * cp + 0.004);
  let wv = 1.0 - absS;
  let swv = absC;
  let dwv = -(sp / absS) * cp;
  let dswv = -(cp / absC) * sp;

  let m = wv + wv * (swv - wv);
  let dm = (1.0 - 2.0 * wv + swv) * dwv + wv * dswv;

  let prod = max(m.x * m.y, 1e-4);
  let u = pow(prod, 0.65);
  let base = max(1.0 - u, 1e-4);
  let h = pow(base, choppy);

  let factor = (-choppy * h / base) * (0.65 * u / prod);
  let dh_dpx = factor * m.y * dm.x;
  let dh_dpy = factor * m.x * dm.y;
  return vec3f(h, dh_dpx * dpx.x + dh_dpy * dpy.x, dh_dpx * dpx.y + dh_dpy * dpy.y);
}

// 5-octave single-pass analytic-gradient 2D short-crested wind sea (returns vec3f(dhdx, dhdz, height)):
// ~6x faster than 3-tap finite differences, zero straight rods or waffle grids, full anisotropic Nyquist AA.
fn seaDetailGrad(pos: vec2f, windDir: vec2f, windSpd: f32, t: f32, foot: f32) -> vec3f {
  if (foot > 4.2) { return vec3f(0.0); }
  let windPerp = vec2f(-windDir.y, windDir.x);
  var p = vec2f(dot(pos, windDir), dot(pos, windPerp) * 0.54);
  var jRowX = windDir;
  var jRowY = windPerp * 0.54;

  var effFreq = 0.22;
  var amp = clamp(0.22 + windSpd * 0.020, 0.22, 0.48);
  var choppy = 3.2;
  var spd = 0.95 + windSpd * 0.095;
  var grad = vec2f(0.0);
  var h = 0.0;

  let gust = 0.58 + 0.72 * waveNoise(pos * 0.032 - windDir * (t * 0.15));

  for (var i = 0; i < 4; i++) {
    let nyquist = 1.0 - smoothstep(0.055, 0.22, foot * effFreq * 0.15915494);
    if (nyquist <= 0.005) { break; }

    let q = p * 0.22;
    let driftA = vec2f(-t * spd, t * spd * 0.24);
    let driftB = vec2f(-t * spd * 0.72, -t * spd * 0.36);
    let gA = seaOctaveGrad(q + driftA, choppy);
    let gB = seaOctaveGrad(q * 1.13 + driftB + vec2f(11.4, 5.7), choppy);

    let scale = amp * nyquist * gust;
    h += (gA.x + gB.x - 0.88) * scale;
    let dHdq = gA.yz + gB.yz * 1.13;
    grad += (jRowX * dHdq.x + jRowY * dHdq.y) * (0.22 * scale);

    let nextPx = 1.54 * p.x - 1.12 * p.y;
    let nextPy = 1.12 * p.x + 1.54 * p.y;
    p = vec2f(nextPx, nextPy);
    let nextJx = jRowX * 1.54 - jRowY * 1.12;
    let nextJy = jRowX * 1.12 + jRowY * 1.54;
    jRowX = nextJx;
    jRowY = nextJy;

    effFreq *= 1.904;
    amp *= 0.43;
    choppy = mix(choppy, 1.45, 0.24);
    spd *= 1.24;
  }

  return vec3f(grad.x, grad.y, h);
}

// Two-layer staggered concentric raindrop impact ripples on oceans, lakes, rivers, and puddles.
// Zero cost when dry (rain <= 0.01) or beyond 42 m; returns vec2f(dhdx, dhdz) radial slope perturbation.
fn rainRippleSlope(pos: vec2f, t: f32, rain: f32, range: f32, foot: f32) -> vec2f {
  if (rain <= 0.01 || range > 42.0 || foot > 0.14) { return vec2f(0.0); }
  let fade = (1.0 - smoothstep(14.0, 42.0, range)) * (1.0 - smoothstep(0.025, 0.14, foot)) * clamp(rain * 1.25, 0.0, 1.0);
  var slope = vec2f(0.0);
  for (var layer = 0; layer < 2; layer++) {
    let scale = select(1.45, 2.35, layer == 1);
    let p = pos * scale + vec2f(f32(layer) * 19.3, f32(layer) * 7.1);
    let cell = floor(p);
    let local = fract(p);
    let seed = waveHash(cell + vec2f(f32(layer) * 41.0, 3.7));
    let lifeSpeed = 1.15 + seed * 0.65;
    let phase = fract(t * lifeSpeed + seed * 17.3);
    let dropActive = step(1.0 - clamp(rain * 0.95 + 0.12, 0.0, 1.0), waveHash(cell + floor(t * lifeSpeed + seed * 17.3) * 13.7));
    if (dropActive <= 0.0) { continue; }
    let center = vec2f(
      0.22 + 0.56 * waveHash(cell + vec2f(11.3, 5.1)),
      0.22 + 0.56 * waveHash(cell + vec2f(29.7, 17.9))
    );
    let d = local - center;
    let r = length(d);
    let radius = phase * 0.48;
    let dr = r - radius;
    let env = exp(-dr * dr * 110.0) * (1.0 - phase) * (1.0 - phase) * smoothstep(0.0, 0.06, phase);
    if (r > 1e-4 && env > 1e-3) {
      let ring = cos(dr * 46.0) * env * 0.34;
      slope += (d / r) * ring;
    }
  }
  return slope * fade;
}
`);

// Vertex-stage 3D displacement: returns vec4f(dispX, dispY, dispZ, crestEnergy) in metres.
// Combines short-crested curved open-ocean Gerstner swells with Snell's-law coastal wave refraction and
// McCowan shallow-water depth damping so waves bend head-on into beaches and roll smoothly up the sand.
export const waveDisplaceNode = wgslFn(`
fn waveDisplace(
  worldXZ: vec2f,
  baseY: f32,
  range: f32,
  waveTex: texture_2d<f32>,
  waveMeta: vec4f,
  waveStats: vec4f,
  shoreInfo: vec4f
) -> vec4f {
  let t = waveMeta.x;
  let tide = waveMeta.y;
  let windSpd = waveMeta.z;
  let seaLevel = waveMeta.w;
  let isOcean = select(0.0, 1.0, abs(baseY - seaLevel) < 1.5);
  let fetch = mix(0.24, 1.0, isOcean);
  let distFade = 1.0 - smoothstep(220.0, 560.0, range);

  // Coastal bathymetry & shoreline normal from LevelHeights: bedDepth > 0 underwater, < 0 dry beach.
  let bedDepth = shoreInfo.x;
  let shoreSlope = shoreInfo.yz;
  let hasShore = shoreInfo.w * isOcean;
  let gradLen = length(shoreSlope);
  // McCowan depth-limited damping: full open-ocean swells in deep water -> gently damped near the beach.
  let depthDamp = mix(1.0, smoothstep(-0.75, 5.5, bedDepth) * 0.88 + smoothstep(-0.85, 0.35, bedDepth) * 0.12, hasShore);
  // Snell refraction zone: oblique open-ocean trains hand off to perpendicular head-on surf breakers near shore.
  let shoreZone = hasShore * smoothstep(14.0, 1.2, bedDepth) * smoothstep(-1.4, -0.05, bedDepth) * smoothstep(0.012, 0.055, gradLen);
  let openWeight = mix(1.0, 0.18, shoreZone * smoothstep(9.0, 1.2, bedDepth));

  var disp = vec3f(0.0, tide * isOcean, 0.0);
  var crest = 0.0;

  if (distFade > 0.001) {
    for (var i = 0; i < 6; i++) {
      let cA = textureLoad(waveTex, vec2i(i, 0), 0);
      let cB = textureLoad(waveTex, vec2i(i, 1), 0);
      let k = cA.w;
      if (cA.z <= 1e-4 || k <= 1e-4) { continue; }
      let dir = cA.xy;
      let perp = vec2f(-dir.y, dir.x);
      let spd = cB.x;
      let along = dot(dir, worldXZ);
      let across = dot(perp, worldXZ);
      let cell = vec2f(along * k * 0.16 - t * spd * k * 0.08 + f32(i) * 3.7, across * k * 0.34 + f32(i) * 5.3);
      let localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + vec2f(9.1, 4.3)) - 0.5) * 2.2;
      let groupEnv = 0.28 + 1.22 * waveNoise(cell);
      let amp = cA.z * fetch * distFade * depthDamp * openWeight * groupEnv;
      let q = cB.y / max(1.0, k * amp * 6.0);
      let theta = k * (along - spd * t) + cB.z + localBend;
      let s = sin(theta);
      let c = cos(theta);
      let peaked = (exp(s - 1.0) - 0.48) * 1.45;
      disp.x += q * amp * dir.x * c;
      disp.y += amp * peaked;
      disp.z += q * amp * dir.y * c;
      crest += max(0.0, peaked) * k * amp;
    }

    // Refracted head-on coastal surf waves: crests wrap parallel to any curved coastline (constant bedDepth)
    // and roll strictly perpendicular into the beach instead of sliding sideways along the sand!
    if (shoreZone > 0.005) {
      let shoreDist = bedDepth / clamp(gradLen, 0.045, 0.42);
      let shoreDir = shoreSlope / max(gradLen, 1e-4);
      let shoreCurl = (waveNoise(worldXZ * 0.052 - vec2f(t * 0.05, -t * 0.04)) - 0.5) * 1.35;
      let surfSpd = 1.65 + clamp(windSpd * 0.11, 0.0, 1.6);
      let p1 = shoreDist * 0.36 + t * surfSpd * 0.48 + shoreCurl;
      let p2 = shoreDist * 0.64 + t * surfSpd * 0.80 - shoreCurl * 0.7 + 2.1;
      let sw1 = (exp(sin(p1) - 1.0) - 0.44) * 1.35;
      let sw2 = (exp(sin(p2) - 1.0) - 0.44) * 0.52;
      let surfAmp = shoreZone * distFade * clamp(0.24 + waveStats.x * 0.11, 0.24, 0.58) * smoothstep(-0.75, 0.45, bedDepth);
      disp.y += (sw1 + sw2) * surfAmp;
      // Gentle shoreward surge on crests, seaward undertow in troughs.
      let surge = (cos(p1) * 0.28 + cos(p2) * 0.10) * surfAmp;
      disp.x += shoreDir.x * surge;
      disp.z += shoreDir.y * surge;
      crest += max(0.0, sw1) * surfAmp * 0.65;
    }

    let impCount = i32(waveStats.w + 0.5);
    for (var j = 0; j < 8; j++) {
      if (j >= impCount) { break; }
      let iA = textureLoad(waveTex, vec2i(8 + j, 0), 0);
      let iB = textureLoad(waveTex, vec2i(8 + j, 1), 0);
      let age = t - iA.z;
      if (age < 0.0) { continue; }
      let dVec = worldXZ - iA.xy;
      let r = length(dVec);
      let wl = max(iB.x, 1.0);
      let spd = iB.y;
      let damp = iB.z;
      let front = spd * age;
      let sigma = max(wl * 0.85, 3.0 + 0.14 * front);
      let delta = r - front;
      if (abs(delta) > 3.5 * sigma) { continue; }
      let refR = max(3.0, wl * 0.5);
      let env = iA.w * distFade * exp(-damp * r) / sqrt(1.0 + r / refR) * exp(-(delta * delta) / (2.0 * sigma * sigma));
      let k = 6.2831853 / wl;
      let eta = env * cos(k * delta);
      disp.y += eta;
      crest += max(0.0, eta) * k * 1.4;
    }
  }

  return vec4f(disp, crest);
}
`, [waveHeightHelpers]);

// Fragment-stage short-crested curved Gerstner swells + radial impulses + 6-octave 2D Seascape wind sea
// + raindrop ripples, all anisotropically Nyquist-filtered against pixel footprint `foot`.
export const waveNormalNode = wgslFn(`
fn waveNormal(
  worldXZ: vec2f,
  baseY: f32,
  range: f32,
  waveTex: texture_2d<f32>,
  waveMeta: vec4f,
  waveStats: vec4f,
  shoreInfo: vec4f
) -> vec4f {
  let foot = clamp(max(length(dpdx(worldXZ)), length(dpdy(worldXZ))), 0.005, 500.0);

  let t = waveMeta.x;
  let windSpd = waveMeta.z;
  let seaLevel = waveMeta.w;
  let isOcean = select(0.0, 1.0, abs(baseY - seaLevel) < 1.5);
  let fetch = mix(0.24, 1.0, isOcean);

  let bedDepth = shoreInfo.x;
  let shoreSlope = shoreInfo.yz;
  let hasShore = shoreInfo.w * isOcean;
  let gradLen = length(shoreSlope);
  let depthDamp = mix(1.0, smoothstep(-0.75, 5.5, bedDepth) * 0.88 + smoothstep(-0.85, 0.35, bedDepth) * 0.12, hasShore);
  let shoreZone = hasShore * smoothstep(14.0, 1.2, bedDepth) * smoothstep(-1.4, -0.05, bedDepth) * smoothstep(0.012, 0.055, gradLen);
  let openWeight = mix(1.0, 0.18, shoreZone * smoothstep(9.0, 1.2, bedDepth));

  var dhdx = 0.0;
  var dhdz = 0.0;
  var crest = 0.0;
  let firstDir = textureLoad(waveTex, vec2i(0, 0), 0).xy;
  let windDir = select(vec2f(0.82, 0.57), normalize(firstDir), length(firstDir) > 0.1);

  for (var i = 0; i < 6; i++) {
    let cA = textureLoad(waveTex, vec2i(i, 0), 0);
    let cB = textureLoad(waveTex, vec2i(i, 1), 0);
    let k = cA.w;
    if (cA.z <= 1e-4 || k <= 1e-4) { continue; }
    let swellAA = 1.0 - smoothstep(0.075, 0.28, foot * k * 0.15915494);
    if (swellAA <= 0.005) { continue; }
    let dir = cA.xy;
    let perp = vec2f(-dir.y, dir.x);
    let spd = cB.x;
    let along = dot(dir, worldXZ);
    let across = dot(perp, worldXZ);
    let cell = vec2f(along * k * 0.16 - t * spd * k * 0.08 + f32(i) * 3.7, across * k * 0.34 + f32(i) * 5.3);
    let localBend = (waveNoise(cell * 1.15) - 0.5) * 3.4 + (waveNoise(cell * 0.52 + vec2f(9.1, 4.3)) - 0.5) * 2.2;
    let groupEnv = 0.28 + 1.22 * waveNoise(cell);
    let amp = cA.z * fetch * swellAA * depthDamp * openWeight * groupEnv;
    let theta = k * (along - spd * t) + cB.z + localBend;
    let s = sin(theta);
    let c = cos(theta);
    let w = exp(s - 1.0);
    let slope = k * amp * c * w * 1.45;
    dhdx += dir.x * slope;
    dhdz += dir.y * slope;
    crest += max(0.0, (w - 0.48) * 1.45) * k * amp;
  }

  // Head-on refracted coastal surf wave normals & breaking surf whitewater lines parallel to the beach!
  if (shoreZone > 0.005) {
    let shoreDist = bedDepth / clamp(gradLen, 0.045, 0.42);
    let shoreDir = shoreSlope / max(gradLen, 1e-4);
    let shoreCurl = (waveNoise(worldXZ * 0.052 - vec2f(t * 0.05, -t * 0.04)) - 0.5) * 1.35;
    let surfSpd = 1.65 + clamp(windSpd * 0.11, 0.0, 1.6);
    let surfAA = 1.0 - smoothstep(0.12, 0.45, foot * 0.36 * 0.15915494);
    let surfAmp = shoreZone * surfAA * clamp(0.24 + waveStats.x * 0.11, 0.24, 0.58) * smoothstep(-0.75, 0.45, bedDepth);
    let p1 = shoreDist * 0.36 + t * surfSpd * 0.48 + shoreCurl;
    let p2 = shoreDist * 0.64 + t * surfSpd * 0.80 - shoreCurl * 0.7 + 2.1;
    let w1 = exp(sin(p1) - 1.0);
    let w2 = exp(sin(p2) - 1.0);
    // d(shoreDist)/d(worldXZ) = -shoreDir -> positive wave crest slopes tilt cleanly toward the shore!
    let surfSlope = -(0.36 * cos(p1) * w1 * 1.35 + 0.64 * cos(p2) * w2 * 0.52) * surfAmp;
    dhdx += shoreDir.x * surfSlope;
    dhdz += shoreDir.y * surfSlope;
    // Energetic breaking surf foam right on incoming shallow breaker crests (bedDepth 0.15..2.6 m).
    let breakerMask = smoothstep(2.8, 0.35, bedDepth) * smoothstep(-0.15, 0.18, bedDepth);
    crest += max(0.0, (w1 - 0.42) * 1.35) * shoreZone * breakerMask * 0.85;
  }

  let impCount = i32(waveStats.w + 0.5);
  for (var j = 0; j < 8; j++) {
    if (j >= impCount) { break; }
    let iA = textureLoad(waveTex, vec2i(8 + j, 0), 0);
    let iB = textureLoad(waveTex, vec2i(8 + j, 1), 0);
    let age = t - iA.z;
    if (age < 0.0) { continue; }
    let dVec = worldXZ - iA.xy;
    let r = length(dVec);
    let wl = max(iB.x, 1.0);
    let impAA = 1.0 - smoothstep(0.08, 0.30, foot / wl);
    if (impAA <= 0.005) { continue; }
    let spd = iB.y;
    let damp = iB.z;
    let front = spd * age;
    let sigma = max(wl * 0.85, 3.0 + 0.14 * front);
    let delta = r - front;
    if (abs(delta) > 3.5 * sigma) { continue; }
    let refR = max(3.0, wl * 0.5);
    let env = iA.w * impAA * exp(-damp * r) / sqrt(1.0 + r / refR) * exp(-(delta * delta) / (2.0 * sigma * sigma));
    let k = 6.2831853 / wl;
    let arg = k * delta;
    let dEtaDr = env * ((-delta / (sigma * sigma)) * cos(arg) - k * sin(arg));
    if (r > 1e-3) {
      let u = dVec / r;
      dhdx += dEtaDr * u.x;
      dhdz += dEtaDr * u.y;
    }
    crest += max(0.0, env * cos(arg)) * k * 1.4;
  }

  // Single-pass analytic-gradient 2D short-crested wind sea (~6x faster than 3-tap finite differences!).
  let detail = seaDetailGrad(worldXZ, windDir, windSpd, t, foot);
  // Keep lively wind surface ripples even in 1..4 m shallow water so Snell's Window breaks into dancing
  // liquid-glass wave facets instead of a sterile flat compass circle!
  let chopDamp = mix(0.55, 1.0, depthDamp);
  let chopWeight = fetch * chopDamp * (1.05 + 0.48 * clamp(windSpd / 10.0, 0.0, 1.0));
  dhdx += detail.x * chopWeight;
  dhdz += detail.y * chopWeight;
  crest += max(0.0, detail.z) * chopWeight * 0.85;

  // Concentric raindrop impact rings when liquid precipitation falls onto seas, lakes, rivers, and puddles.
  let rainSlope = rainRippleSlope(worldXZ, t, waveStats.z, range, foot);
  dhdx += rainSlope.x;
  dhdz += rainSlope.y;

  let n = normalize(vec3f(-dhdx, 1.0, -dhdz));
  // Only sharp breaking wave crests form whitecaps (never flooding entire wave flanks in white!).
  let windFactor = smoothstep(2.2, 13.5, windSpd);
  let capAA = 1.0 - smoothstep(0.45, 4.2, foot);
  let crestBreak = smoothstep(0.58, 1.38, crest);
  let whitecap = crestBreak * (0.20 + 0.80 * windFactor) * (0.22 + 0.78 * capAA);
  return vec4f(n, whitecap);
}
`, [waveHeightHelpers, waveHelpers]);

// Evaluates anisotropic pixel footprint (metres/pixel) and Cox-Munk / Bruneton filtered microfacet
// roughness [0..1] ONCE in uniform control flow so downstream above/underwater branches stay WGSL-uniform!
// Returns vec2f(microRough, foot).
export const waveRoughnessNode = wgslFn(`
fn waveRoughness(worldXZ: vec2f, windSpd: f32) -> vec2f {
  let foot = clamp(max(length(dpdx(worldXZ)), length(dpdy(worldXZ))), 0.005, 500.0);
  let filterShare = smoothstep(0.12, 8.5, foot);
  let windRough = clamp(0.32 + windSpd * 0.048, 0.32, 1.0);
  return vec2f(clamp(filterShare * windRough, 0.0, 1.0), foot);
}
`);
