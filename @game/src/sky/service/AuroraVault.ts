// Cohesive 3D volumetric OVATION Prime aurora service (~225 lines): owns the thermospheric dipole-L-shell
// raymarch WGSL shader, far-plane additive mesh, and per-frame geomagnetic uniform projection from CelestialFrame.
import {
  AdditiveBlending, DoubleSide, LessEqualDepth, Mesh, MeshBasicNodeMaterial, type Node, type Object3D,
  type PerspectiveCamera, PlaneGeometry, Vector2, Vector3, Vector4,
} from "three/webgpu";
import { Fn, float, positionLocal, screenCoordinate, uniform, vec4, wgslFn } from "three/tsl";
import type { CelestialFrame, SphereFrame } from "../../../contract/GameBridge";
import { auroraHelpers } from "../fn/auroraReflect";
import { skyTransmittance } from "../fn/radiance";
import type { AuroraNodes } from "../type/AuroraNodes";
import type { SkyNodes } from "../type/SkyNodes";

// 3D volumetric OVATION Prime aurora raymarch across Earth's thermosphere (92..340 km) along curved magnetic
// dipole L-shells (cos^2(lambda_m)/r = const). Naturally produces vertical curtains from afar, overhead
// auroral coronas near the magnetic oval, and glowing polar rings from high altitude / orbit.
// ovalParams: x=ovalLatRad, y=ovalWidthRad, z=intensity, w=electronEnergyKeV
// chemTime:   x=oxygenShare, y=nitrogenShare, z=timeSec, w=darkMask
const auroraMarchNode = wgslFn(`
fn auroraMarch(
  ndc: vec2f,
  camRight: vec3f,
  camUp: vec3f,
  camForward: vec3f,
  lens: vec2f,
  ecefEast: vec3f,
  ecefUp: vec3f,
  ecefSouth: vec3f,
  eyeEcefNorm: vec3f,
  dipoleNorth: vec3f,
  sunEcef: vec3f,
  ovalParams: vec4f,
  chemTime: vec4f,
  px: vec2f
) -> vec3f {
  let intensity = ovalParams.z;
  let darkMask = chemTime.w;
  if (intensity <= 0.01 || darkMask <= 0.002) { return vec3f(0.0); }

  let dirEnu = normalize(camForward + camRight * (ndc.x * lens.x) + camUp * (ndc.y * lens.y));
  let rd = normalize(ecefEast * dirEnu.x + ecefUp * dirEnu.y + ecefSouth * dirEnu.z);
  let ro = eyeEcefNorm;

  // Thermospheric emission shell in normalized planet radii (Earth R = 6371 km): 92 km .. 340 km.
  let rInner = 1.0 + 92.0 / 6371.0;
  let rOuter = 1.0 + 340.0 / 6371.0;
  let rFoot = 1.0 + 110.0 / 6371.0;

  let hitOuter = auroraRaySphere(ro, rd, rOuter);
  if (hitOuter.y <= 0.0) { return vec3f(0.0); }
  let hitPlanet = auroraRaySphere(ro, rd, 1.0);
  let hitInner = auroraRaySphere(ro, rd, rInner);

  var tStart = max(0.0, hitOuter.x);
  var tEnd = hitOuter.y;
  // Clip against Earth's solid horizon.
  if (hitPlanet.x > 0.0) { tEnd = min(tEnd, hitPlanet.x); }
  // When standing on the ground (inside rInner), march from exiting rInner to exiting rOuter.
  if (length(ro) < rInner) {
    if (hitInner.y <= 0.0) { return vec3f(0.0); }
    tStart = max(tStart, hitInner.y);
  }
  if (tEnd <= tStart) { return vec3f(0.0); }

  // Magnetic noon direction perpendicular to dipole axis for MLT midnight substorm asymmetry.
  let rawNoon = sunEcef - dipoleNorth * dot(sunEcef, dipoleNorth);
  let noonLen = max(length(rawNoon), 1e-4);
  let noonDir = rawNoon / noonLen;
  let magEast = normalize(cross(dipoleNorth, noonDir));

  let ovalLat = ovalParams.x;
  let ovalWidth = max(ovalParams.y, 0.025);
  let energyKeV = ovalParams.w;
  let o2 = chemTime.x;
  let n2 = chemTime.y;
  let tSec = chemTime.z;
  let pinkGate = smoothstep(3.2, 7.5, energyKeV);

  let steps = 18;
  let dt = (tEnd - tStart) / f32(steps);
  let ign = fract(52.9829189 * fract(dot(px, vec2f(0.06711056, 0.00583715))));

  var accum = vec3f(0.0);
  for (var i = 0; i < 18; i++) {
    // Full [0..1) step jitter ensures zero unsampled gaps (eliminating horizon zebra slicing!).
    let t = tStart + (f32(i) + ign) * dt;
    let p = ro + rd * t;
    let r = length(p);
    let hKm = (r - 1.0) * 6371.0;
    if (hKm < 90.0 || hKm > 345.0) { continue; }

    let u = p / r;
    let sinMag = clamp(dot(u, dipoleNorth), -1.0, 1.0);
    let cosMag = sqrt(max(0.0, 1.0 - sinMag * sinMag));
    // Dipole field-line L-shell projection to 110 km footpoint -> automatic magnetic inclination & overhead corona!
    let cosFoot = clamp(cosMag * sqrt(rFoot / r), 0.0, 1.0);
    let latFoot = acos(cosFoot);

    let horiz = u - dipoleNorth * sinMag;
    let hLen = max(length(horiz), 1e-4);
    let hUnit = horiz / hLen;
    let midnight = -dot(hUnit, noonDir);
    let magLon = atan2(dot(hUnit, magEast), dot(hUnit, noonDir));

    // OVATION Prime midnight-shifted oval (both northern Borealis and southern Australis).
    let targetLat = ovalLat - 0.061 * midnight;
    let dLat = (latFoot - targetLat) / ovalWidth;
    if (abs(dLat) > 2.4) { continue; }
    let ovalEnv = exp(-dLat * dLat);
    let mltGain = 0.35 + 0.95 * clamp(midnight * 0.5 + 0.5, 0.0, 1.0);

    let curtain = auroraCurtain(magLon, dLat, tSec);

    // Physical emission altitude profiles (NASA Science) modulated by deep-time O2/N2 atmospheric chemistry.
    let profPink = exp(-pow((hKm - 99.0) / 8.5, 2.0)) * pinkGate * n2;
    let profGreen = exp(-pow((hKm - 128.0) / 34.0, 2.0)) * o2;
    let profBlue = exp(-pow((hKm - 135.0) / 42.0, 2.0)) * n2 * (0.28 + 0.72 * (1.0 - o2));
    let profRed = exp(-pow((hKm - 238.0) / 62.0, 2.0)) * (0.22 + 0.78 * o2);

    let emitCol = vec3f(0.96, 0.20, 0.65) * profPink * 0.95
                + vec3f(0.10, 0.98, 0.42) * profGreen * 1.15
                + vec3f(0.22, 0.48, 1.00) * profBlue * 0.75
                + vec3f(0.92, 0.09, 0.14) * profRed * 0.68;

    // Path-length weight normalized so horizon views stay lush without blowing out to white.
    let stepWeight = min(dt * 9.5, 0.165);
    accum += emitCol * (ovalEnv * mltGain * curtain * intensity * stepWeight);
  }

  return accum * darkMask;
}
`, [auroraHelpers]);

export function createAuroraVault(parent: Object3D, sky: SkyNodes) {
  const geometry = new PlaneGeometry(2, 2);
  const camRight = uniform(new Vector3(1, 0, 0));
  const camUp = uniform(new Vector3(0, 1, 0));
  const camForward = uniform(new Vector3(0, 0, -1));
  const lens = uniform(new Vector2(1, 1));
  const ecefEast = uniform(new Vector3(1, 0, 0));
  const ecefUp = uniform(new Vector3(0, 0, 1));
  const ecefSouth = uniform(new Vector3(0, -1, 0));
  const eyeEcefNorm = uniform(new Vector3(1, 0, 0));
  const dipoleNorth = uniform(new Vector3(0, 0, 1));
  const sunEcef = uniform(new Vector3(1, 0, 0));
  const ovalParams = uniform(new Vector4(1.18, 0.08, 0, 2));
  const chemTime = uniform(new Vector4(1, 0.5, 0, 0));

  const material = new MeshBasicNodeMaterial({
    side: DoubleSide,
    transparent: true,
    depthTest: true,
    depthWrite: false,
    depthFunc: LessEqualDepth,
    blending: AdditiveBlending,
    fog: false,
  });

  // Full-screen quad pinned to reversed-depth infinite far plane (clip.z = 0.0), occluded by terrain & covered by clouds.
  material.vertexNode = vec4(positionLocal.xy, float(0), float(1));
  material.colorNode = Fn(() => {
    const ndc = positionLocal.xy;
    const dirEnu = camForward.add(camRight.mul(ndc.x.mul(lens.x))).add(camUp.mul(ndc.y.mul(lens.y))).normalize();
    const trans = skyTransmittance(sky, dirEnu);
    const glow = auroraMarchNode({
      ndc,
      camRight,
      camUp,
      camForward,
      lens,
      ecefEast,
      ecefUp,
      ecefSouth,
      eyeEcefNorm,
      dipoleNorth,
      sunEcef,
      ovalParams,
      chemTime,
      px: screenCoordinate.xy,
    }) as Node<"vec3">;
    return vec4(glow.mul(trans), 1);
  })();

  const mesh = new Mesh(geometry, material);
  mesh.frustumCulled = false;
  mesh.matrixAutoUpdate = false;
  mesh.renderOrder = -7;
  parent.add(mesh);

  const nodes: AuroraNodes = {
    ecefEast,
    ecefUp,
    ecefSouth,
    eyeEcefNorm,
    dipoleNorth,
    sunEcef,
    ovalParams,
    chemTime,
  };

  return {
    nodes,
    update(camera: PerspectiveCamera, sphere: SphereFrame | undefined, celestial: CelestialFrame | undefined, timeSec: number) {
      const au = celestial?.aurora;
      const skyBright = sky.skyBrightness.value * sky.atmosphereScale.value;
      const darkMask = Math.max(0, Math.min(1, (0.30 - skyBright) / 0.27));
      if (!sphere || !au || sky.plain.value > 0.5 || au.intensity <= 0.01 || darkMask <= 0.002) {
        mesh.visible = false;
        ovalParams.value.z = 0;
        chemTime.value.w = 0;
        return;
      }
      mesh.visible = true;
      camera.updateMatrixWorld();
      const e = camera.matrixWorld.elements;
      camRight.value.set(e[0], e[1], e[2]).normalize();
      camUp.value.set(e[4], e[5], e[6]).normalize();
      camForward.value.set(-e[8], -e[9], -e[10]).normalize();
      const tanHalf = Math.tan((camera.fov * Math.PI) / 360);
      lens.value.set(tanHalf * camera.aspect, tanHalf);

      ecefEast.value.set(...sphere.east);
      ecefUp.value.set(...sphere.up);
      ecefSouth.value.set(...sphere.south);
      const invR = 1 / Math.max(sphere.radius, 1);
      eyeEcefNorm.value.set(sphere.ecefEye[0] * invR, sphere.ecefEye[1] * invR, sphere.ecefEye[2] * invR);

      dipoleNorth.value.set(...au.dipoleNorthEcef).normalize();
      const s = sky.skySun.value;
      sunEcef.value.set(
        sphere.east[0] * s.x + sphere.up[0] * s.y + sphere.south[0] * s.z,
        sphere.east[1] * s.x + sphere.up[1] * s.y + sphere.south[1] * s.z,
        sphere.east[2] * s.x + sphere.up[2] * s.y + sphere.south[2] * s.z,
      ).normalize();

      ovalParams.value.set(au.ovalLatRad, au.ovalWidthRad, au.intensity, au.electronEnergyKeV);
      chemTime.value.set(au.oxygenShare, au.nitrogenShare, timeSec, darkMask);
    },
    dispose() {
      parent.remove(mesh);
      geometry.dispose();
      material.dispose();
    },
  };
}
