import { clamp, dot, float, length, max, mix, normalize, smoothstep, vec3 } from "three/tsl";
import type { Node } from "three/webgpu";
import type { SkyNodes } from "../type/SkyNodes";

type Float = Node<"float"> | number;

// Physically-driven surface lighting:
// 1. Anisotropic sky hemisphere irradiance (zenith Rayleigh blue, active-light azimuth side sky, anti-side cool sky)
//    blended with reflected ground bounce below (clamped <= 0.88 so undersides never extrapolate negative RGB!).
// 2. Unified direct irradiance from the dominant sky source (Sun by day; Moon, Venus or bright fireball by night),
//    shadowed by cascaded soft PCF maps + cloud shadows; circumsolar aureole dip scales with real direct light so
//    moonless nights & twilight never cast phantom zenith shadows.
export function faceLight(sky: SkyNodes, normal: Node<"vec3">, open: Float, sunlit: Float, ground?: Node<"vec3">) {
  // Smoothly align side-vs-anti sky azimuth from Sun to Moon ONLY when the Sun sets AND the Moon is visibly up,
  // avoiding any 1-frame twilight snap or degenerate (0, 1, 0) fallback on moonless nights.
  const sunHoriz = normalize(vec3(sky.skySun.x, float(0), sky.skySun.z).add(vec3(1e-5, 0, 0)));
  const moonLen = length(sky.skyMoon.xz);
  const moonHoriz = vec3(sky.skyMoon.x, float(0), sky.skyMoon.z).div(max(moonLen, float(1e-4)));
  const moonActive = smoothstep(0.015, 0.06, sky.skyMoon.y).mul(smoothstep(0.001, 0.01, moonLen));
  const azNightBlend = smoothstep(0.02, -0.04, sky.skySun.y).mul(moonActive);
  const sunSide = dot(normal, sunHoriz).mul(0.5).add(0.5);
  const moonSide = dot(normal, moonHoriz).mul(0.5).add(0.5);
  const sideShare = clamp(mix(sunSide, moonSide, azNightBlend), 0, 1);
  const horizSky = mix(sky.skyAntiLight, sky.skySideLight, sideShare);

  // Upper hemisphere blends horizon sky at N.y = 0 to zenith sky at N.y = 1; overhangs cap ground-bounce share at 0.88.
  const upShare = clamp(normal.y, 0, 1);
  const downShare = clamp(normal.y.negate(), 0, 1);
  const skyDome = mix(horizSky, sky.skyLight, upShare.mul(0.75).add(0.15));
  const below = ground ?? sky.groundLight;
  const groundShare = clamp(downShare.mul(0.66).add(upShare.oneMinus().mul(0.22)), 0, 0.88);
  const ambient = mix(skyDome, below, groundShare).mul(open);

  // Occluding the bright circumsolar/lunar aureole deepens diffuse sky fill ONLY when a real directional source is lit.
  const sunLum = dot(sky.sunLight.rgb, vec3(0.2126, 0.7152, 0.0722));
  const skyLum = max(dot(sky.skyLight.rgb, vec3(0.2126, 0.7152, 0.0722)), float(1e-4));
  const aureoleDip = clamp(sunLum.div(skyLum), 0, 1).mul(0.16);
  const skyFill = ambient.mul(mix(aureoleDip.oneMinus(), float(1), sunlit));
  const ndl = max(dot(normal, sky.sunDirection), 0);
  const direct = sky.sunLight.mul(ndl).mul(sunlit).mul(mix(1, open, 0.35));
  return skyFill.add(direct);
}
