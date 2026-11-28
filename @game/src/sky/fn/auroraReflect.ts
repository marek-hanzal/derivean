import { wgsl, wgslFn } from "three/tsl";

// Shared WGSL procedural curtain & ray-sphere helpers used by both the full-sky `AuroraVault` raymarch
// and the fast 4-step `auroraReflectNode` water-reflection evaluator.
export const auroraHelpers = wgsl(`
fn auroraHash(p: vec2f) -> f32 {
  let q = fract(p * vec2f(127.1, 311.7));
  let d = dot(q, q + 34.5);
  return fract((q.x + d) * (q.y + d));
}

fn auroraNoise(p: vec2f) -> f32 {
  let i = floor(p);
  let f = fract(p);
  let u = f * f * (3.0 - 2.0 * f);
  let a = auroraHash(i);
  let b = auroraHash(i + vec2f(1.0, 0.0));
  let c = auroraHash(i + vec2f(0.0, 1.0));
  let d = auroraHash(i + vec2f(1.0, 1.0));
  return mix(mix(a, b, u.x), mix(c, d, u.x), u.y);
}

fn auroraCurtain(lon: f32, latNorm: f32, t: f32) -> f32 {
  let warp = auroraNoise(vec2f(lon * 2.6 + t * 0.06, latNorm * 1.4 - t * 0.03)) * 1.15;
  let fold1 = sin(latNorm * 5.2 + warp * 3.8 + sin(lon * 4.0 - t * 0.14) * 1.2);
  let ribbon1 = pow(clamp(1.0 - abs(fold1), 0.0, 1.0), 3.4);
  let fold2 = sin(latNorm * 8.5 - warp * 2.9 + cos(lon * 6.5 + t * 0.19) * 1.1);
  let ribbon2 = pow(clamp(1.0 - abs(fold2), 0.0, 1.0), 4.0) * 0.65;
  let rays = 0.55 + 0.45 * auroraNoise(vec2f(lon * 38.0 + t * 0.45, latNorm * 3.2 + warp));
  let diffuseVeil = 0.16 * (0.65 + 0.35 * warp);
  return (ribbon1 + ribbon2) * rays + diffuseVeil;
}

fn auroraRaySphere(ro: vec3f, rd: vec3f, radius: f32) -> vec2f {
  let b = dot(ro, rd);
  let c = dot(ro, ro) - radius * radius;
  let disc = b * b - c;
  if (disc < 0.0) { return vec2f(1e9, -1e9); }
  let s = sqrt(disc);
  return vec2f(-b - s, -b + s);
}
`);

// Fast 4-step physical dipole-shell aurora reflection along a water mirror ray `dirEnu`.
// Zero cost during daytime or quiet geomagnetic periods (exits immediately on uniform check).
export const auroraReflectNode = wgslFn(`
fn auroraReflect(
  dirEnu: vec3f,
  ecefEast: vec3f,
  ecefUp: vec3f,
  ecefSouth: vec3f,
  eyeEcefNorm: vec3f,
  dipoleNorth: vec3f,
  sunEcef: vec3f,
  ovalParams: vec4f,
  chemTime: vec4f
) -> vec3f {
  let intensity = ovalParams.z;
  let darkMask = chemTime.w;
  if (intensity <= 0.01 || darkMask <= 0.002) { return vec3f(0.0); }

  let rd = normalize(ecefEast * dirEnu.x + ecefUp * dirEnu.y + ecefSouth * dirEnu.z);
  let ro = eyeEcefNorm;

  let rInner = 1.0 + 92.0 / 6371.0;
  let rOuter = 1.0 + 340.0 / 6371.0;
  let rFoot = 1.0 + 110.0 / 6371.0;

  let hitOuter = auroraRaySphere(ro, rd, rOuter);
  if (hitOuter.y <= 0.0) { return vec3f(0.0); }
  let hitInner = auroraRaySphere(ro, rd, rInner);

  var tStart = max(0.0, hitOuter.x);
  let tEnd = hitOuter.y;
  if (length(ro) < rInner) {
    if (hitInner.y <= 0.0) { return vec3f(0.0); }
    tStart = max(tStart, hitInner.y);
  }
  if (tEnd <= tStart) { return vec3f(0.0); }

  let rawNoon = sunEcef - dipoleNorth * dot(sunEcef, dipoleNorth);
  let noonDir = rawNoon / max(length(rawNoon), 1e-4);
  let magEast = normalize(cross(dipoleNorth, noonDir));

  let ovalLat = ovalParams.x;
  let ovalWidth = max(ovalParams.y, 0.025);
  let pinkGate = smoothstep(3.2, 7.5, ovalParams.w);
  let o2 = chemTime.x;
  let n2 = chemTime.y;
  let tSec = chemTime.z;

  let dt = (tEnd - tStart) * 0.25;
  var accum = vec3f(0.0);
  for (var i = 0; i < 4; i++) {
    let t = tStart + (f32(i) + 0.5) * dt;
    let p = ro + rd * t;
    let r = length(p);
    let hKm = (r - 1.0) * 6371.0;
    if (hKm < 90.0 || hKm > 345.0) { continue; }

    let u = p / r;
    let sinMag = clamp(dot(u, dipoleNorth), -1.0, 1.0);
    let cosMag = sqrt(max(0.0, 1.0 - sinMag * sinMag));
    let latFoot = acos(clamp(cosMag * sqrt(rFoot / r), 0.0, 1.0));

    let horiz = u - dipoleNorth * sinMag;
    let hUnit = horiz / max(length(horiz), 1e-4);
    let midnight = -dot(hUnit, noonDir);
    let magLon = atan2(dot(hUnit, magEast), dot(hUnit, noonDir));

    let dLat = (latFoot - (ovalLat - 0.061 * midnight)) / ovalWidth;
    if (abs(dLat) > 2.5) { continue; }
    let ovalEnv = exp(-dLat * dLat);
    let mltGain = 0.35 + 0.95 * clamp(midnight * 0.5 + 0.5, 0.0, 1.0);
    let curtain = auroraCurtain(magLon, dLat, tSec);

    let profPink = exp(-pow((hKm - 99.0) / 8.5, 2.0)) * pinkGate * n2;
    let profGreen = exp(-pow((hKm - 128.0) / 34.0, 2.0)) * o2;
    let profBlue = exp(-pow((hKm - 135.0) / 42.0, 2.0)) * n2 * (0.28 + 0.72 * (1.0 - o2));
    let profRed = exp(-pow((hKm - 238.0) / 62.0, 2.0)) * (0.22 + 0.78 * o2);

    let emitCol = vec3f(0.96, 0.20, 0.65) * profPink * 0.95
                + vec3f(0.10, 0.98, 0.42) * profGreen * 1.15
                + vec3f(0.22, 0.48, 1.00) * profBlue * 0.75
                + vec3f(0.92, 0.09, 0.14) * profRed * 0.68;

    let stepWeight = min(dt * 9.5, 0.72);
    accum += emitCol * (ovalEnv * mltGain * curtain * intensity * stepWeight);
  }

  return accum * darkMask;
}
`, [auroraHelpers]);
