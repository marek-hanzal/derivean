// Physically-based Descartes + Airy wave-optics atmospheric rainbow shader (~85 lines):
// - Primary bow (40.4-42.3 deg, red outside -> violet inside) + bright interior zero-order skylight
// - Alexander's dark band (42.5-50.2 deg)
// - Secondary bow (50.6-53.4 deg, inverted spectrum: violet inside -> red outside)
// - Up to 3 stacked Airy supernumerary interference bows trailing inside the primary bow (39.5, 38.6, 37.7 deg)
// - Strictly depth-occluded against foreground terrain and physically driven by direct sunlight + active rain/mist.
import { wgslFn } from "three/tsl";

export const rainbowNode = wgslFn(`
fn atmosphericRainbow(
  baseColor: vec3f,
  direction: vec3f,
  sunDir: vec3f,
  sunColor: vec3f,
  sceneDist: f32,
  rainbowParams: vec4f
) -> vec3f {
  // rainbowParams: x = intensity (0..1), y = supernumeraryStrength (0..1), z = alexanderDark (0..1), w = rainStartDistM
  let strength = rainbowParams.x;
  if (strength <= 0.002 || sunDir.y <= 0.005) { return baseColor; }

  // Angle from the exact antisolar point (-sunDir) in degrees.
  let cosAnti = clamp(dot(direction, -sunDir), -1.0, 1.0);
  // Fast early exit outside the 34..56 deg rainbow angular cone (skips 90%+ of screen pixels!).
  if (cosAnti < 0.54 || cosAnti > 0.83) { return baseColor; }

  let deg = degrees(acos(cosAnti));
  // Depth gate anchored to actual nearest rain curtain distance so distant showers never paint foreground hills (DREV-027).
  let rStart = max(rainbowParams.w, 22.0);
  let rFade = max(238.0, rStart * 0.25);
  let depthVis = smoothstep(rStart, rStart + rFade, sceneDist);
  if (depthVis <= 0.001) { return baseColor; }

  // Smooth Gaussian spectral dispersion matching water refractive index n(lambda) = 1.331..1.344.
  let pR = exp(-pow((deg - 42.02) / 0.56, 2.0));
  let pY = exp(-pow((deg - 41.62) / 0.48, 2.0));
  let pG = exp(-pow((deg - 41.22) / 0.48, 2.0));
  let pC = exp(-pow((deg - 40.86) / 0.46, 2.0));
  let pB = exp(-pow((deg - 40.56) / 0.46, 2.0));
  let pV = exp(-pow((deg - 40.26) / 0.44, 2.0));
  let primaryRgb = vec3f(1.00, 0.12, 0.04) * pR
                 + vec3f(0.96, 0.72, 0.06) * pY
                 + vec3f(0.14, 0.92, 0.24) * pG
                 + vec3f(0.06, 0.76, 0.96) * pC
                 + vec3f(0.14, 0.34, 1.00) * pB
                 + vec3f(0.56, 0.14, 0.95) * pV;

  // Secondary rainbow (double internal reflection, inverted spectrum 50.6..53.3 deg, ~34% brightness).
  let sV = exp(-pow((deg - 50.75) / 0.62, 2.0));
  let sB = exp(-pow((deg - 51.20) / 0.65, 2.0));
  let sG = exp(-pow((deg - 51.80) / 0.70, 2.0));
  let sY = exp(-pow((deg - 52.35) / 0.72, 2.0));
  let sR = exp(-pow((deg - 52.95) / 0.78, 2.0));
  let secondaryRgb = (vec3f(0.54, 0.15, 0.92) * sV
                    + vec3f(0.12, 0.42, 0.98) * sB
                    + vec3f(0.16, 0.88, 0.28) * sG
                    + vec3f(0.94, 0.70, 0.08) * sY
                    + vec3f(0.98, 0.16, 0.06) * sR) * 0.34;

  // Airy wave-optics supernumerary bows: up to 3 trailing pastel arcs inside the primary bow!
  let supW = rainbowParams.y;
  let sn1G = exp(-pow((deg - 39.48) / 0.34, 2.0));
  let sn1M = exp(-pow((deg - 39.12) / 0.34, 2.0));
  let sn2G = exp(-pow((deg - 38.52) / 0.36, 2.0));
  let sn2M = exp(-pow((deg - 38.14) / 0.36, 2.0));
  let sn3G = exp(-pow((deg - 37.55) / 0.38, 2.0));
  let sn3M = exp(-pow((deg - 37.18) / 0.38, 2.0));
  let superRgb = (vec3f(0.28, 0.92, 0.56) * (sn1G * 0.42 + sn2G * 0.26 + sn3G * 0.14)
                + vec3f(0.88, 0.34, 0.84) * (sn1M * 0.36 + sn2M * 0.22 + sn3M * 0.12)) * supW;

  // Bright interior skylight (feathered cleanly inside the 34 deg cone edge to avoid any ring step) + Alexander's dark band.
  let insideGlow = smoothstep(34.3, 36.6, deg) * smoothstep(41.8, 38.0, deg) * 0.065;
  let alexMask = smoothstep(42.2, 43.8, deg) * (1.0 - smoothstep(49.2, 51.0, deg));
  let alexFactor = 1.0 - alexMask * 0.11 * strength * rainbowParams.z * depthVis;

  // Preserve sunset red/gold chromaticity and sub-linear energy so low-sun crimson rainbows stay vivid.
  let sunLum = max(dot(sunColor, vec3f(0.2126, 0.7152, 0.0722)), 0.001);
  let sunTint = sunColor / max(sunLum, 0.05);
  let sunEnergy = pow(clamp(sunLum / 1.8, 0.0, 1.0), 0.45) * 0.32;
  let totalBow = (primaryRgb + secondaryRgb + superRgb + vec3f(insideGlow)) * sunTint * sunEnergy * strength * depthVis;
  return baseColor * alexFactor + totalBow;
}
`);
