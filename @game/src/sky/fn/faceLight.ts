import { clamp, dot, max, mix, normalize, vec3 } from "three/tsl";
import type { Node } from "three/webgpu";
import type { SkyNodes } from "../type/SkyNodes";

type Float = Node<"float"> | number;

// Physically-driven surface lighting:
// 1. Anisotropic sky hemisphere irradiance (zenith Rayleigh blue, solar-azimuth Mie horizon, anti-solar cool sky)
//    blended with reflected ground bounce below, attenuated by micro-scale voxel corner occlusion `open`.
// 2. Unified direct irradiance from the dominant sky source (Sun by day; Moon, Venus or bright fireball by night),
//    shadowed by cascaded soft PCF maps + cloud shadows, with multi-bounce cavity softening.
export function faceLight(sky: SkyNodes, normal: Node<"vec3">, open: Float, sunlit: Float, ground?: Node<"vec3">) {
  // Horizontal alignment towards the Sun's azimuth so slopes & risers catch warm solar-side sky vs cool anti-solar sky.
  const sunHoriz = normalize(vec3(sky.skySun.x, 0.0001, sky.skySun.z));
  const sideShare = clamp(dot(normal, sunHoriz).mul(0.5).add(0.5), 0, 1);
  const horizSky = mix(sky.skyAntiLight, sky.skySideLight, sideShare);

  // Upper hemisphere blends horizon sky at N.y = 0 to zenith sky at N.y = 1; lower hemisphere sees reflected ground bounce.
  const upShare = clamp(normal.y, 0, 1);
  const downShare = clamp(normal.y.negate(), 0, 1);
  const skyDome = mix(horizSky, sky.skyLight, upShare.mul(0.75).add(0.15));
  const below = ground ?? sky.groundLight;
  const ambient = mix(skyDome, below, downShare.mul(0.85).add(normal.y.oneMinus().mul(0.22))).mul(open);

  // Occluding the bright circumsolar Mie aureole (whether by a passing cloud or a cliff) softly deepens the
  // diffuse sky fill by ~16%, giving shadows cool atmospheric depth even on snow and pale terrain.
  const skyFill = ambient.mul(mix(0.84, 1.0, sunlit));
  const ndl = max(dot(normal, sky.sunDirection), 0);
  const direct = sky.sunLight.mul(ndl).mul(sunlit).mul(mix(1, open, 0.35));
  return skyFill.add(direct);
}
