import type { Color, Texture, UniformNode, Vector2, Vector3, Vector4 } from "three/webgpu";

// The light of the hour, the physical atmosphere and the J2000 celestial frame shared by every node material.
// Colours are linear radiance.
export interface SkyNodes {
  // Unit vectors towards the refracted Sun and S2 Moon in local ENU.
  skySun: UniformNode<"vec3", Vector3>;
  skyMoon: UniformNode<"vec3", Vector3>;
  // Planet radius in metres (0 disables spherical horizon curvature).
  sphereRadius: UniformNode<"float", number>;
  // Physically computed clear-sky zenith, horizon, solar glow and sun disc colours (also read by clouds & aerial fade).
  skyZenith: UniformNode<"color", Color>;
  skyHorizon: UniformNode<"color", Color>;
  skyGlow: UniformNode<"color", Color>;
  sunDisc: UniformNode<"color", Color>;
  // The dome's own light, before any cloud: what lights the clouds themselves (SkyLight.domeLight).
  clearSky: UniformNode<"color", Color>;
  // Active primary directional light (Sun by day; Moon, brightest Venus, or bright fireball by night under one rule).
  sunDirection: UniformNode<"vec3", Vector3>;
  sunLight: UniformNode<"color", Color>;
  // Dedicated scotopic-adapted lunar direct irradiance (shared by clouds & rain curtains under the same rule as terrain).
  moonLight: UniformNode<"color", Color>;
  // Reference linear white diffuse radiance (fallen / pi) so screen-space GTAO/SSGI stays exposure-invariant day & night.
  refLuminance: UniformNode<"float", number>;
  // Anisotropic physically-driven hemisphere ambient: zenith sky, solar-side horizon, anti-solar horizon, and ground bounce.
  skyLight: UniformNode<"color", Color>;
  skySideLight: UniformNode<"color", Color>;
  skyAntiLight: UniformNode<"color", Color>;
  groundLight: UniformNode<"color", Color>;
  // The air (Air): render-space height of the sea, weather haze & spectrum, Rayleigh clean air, and veil.
  airSea: UniformNode<"float", number>;
  airHaze: UniformNode<"vec3", Vector3>;
  airHazeSpectrum: UniformNode<"vec3", Vector3>;
  airClean: UniformNode<"vec4", Vector4>;
  airShare: UniformNode<"float", number>;
  airEnd: UniformNode<"vec2", Vector2>;
  airVeil: UniformNode<"vec4", Vector4>;
  airEye: UniformNode<"vec4", Vector4>;
  // J2000 equatorial axes (+X, +Y, +Z) in local ENU (includes S2 sidereal rotation & axial precession).
  celestialX: UniformNode<"vec3", Vector3>;
  celestialY: UniformNode<"vec3", Vector3>;
  celestialZ: UniformNode<"vec3", Vector3>;
  // Eye altitude above sea/planet (m), atmospheric density scale exp(-alt/H_R), sky dome luminance (for star contrast),
  // S2 solar eclipse disc coverage [0,1], Moon state (x=illumination, y=umbralCoverage), and wall-clock time (s).
  eyeAltitude: UniformNode<"float", number>;
  atmosphereScale: UniformNode<"float", number>;
  skyBrightness: UniformNode<"float", number>;
  solarEclipse: UniformNode<"float", number>;
  moonState: UniformNode<"vec2", Vector2>;
  skyTime: UniformNode<"float", number>;
  // 1 for plain relief shading.
  plain: UniformNode<"float", number>;
  // Handheld flashlight (toggle F: Off / Pocket / Searchlight / Overdrive):
  // flashOrigin = (renderX, renderY, renderZ, maxRange), flashDir = (dirX, dirY, dirZ, power),
  // flashCone = (innerCos, outerCos, refDist, 0).
  flashOrigin: UniformNode<"vec4", Vector4>;
  flashDir: UniformNode<"vec4", Vector4>;
  flashCone: UniformNode<"vec4", Vector4>;
  // Optional precomputed 128x64 horizon-dense Sky-View Radiance LUT (`SkyLut.ts`).
  skyLut?: Texture;
}
