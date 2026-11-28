import type { Color, Vector3 } from "three/webgpu";

// The light of the hour, as uniforms every shader that needs the sky shares. Colours are linear radiance.
export interface SkyLight {
  // Unit vector towards the sun (refracted near horizon); below the horizon at night.
  skySun: { value: Vector3 };
  skyZenith: { value: Color };
  skyHorizon: { value: Color };
  // Warm Mie/Rayleigh forward-scatter light around the low sun.
  skyGlow: { value: Color };
  // Un-eclipsed solar photosphere radiance after atmospheric extinction; black at night.
  sunDisc: { value: Color };
  // Direct sunlight after atmospheric extinction and solar eclipse coverage, times its strength; black at night.
  sunLight: { value: Color };
  // Light from the clear sky onto level ground (zenith-weighted), from the air's own scattering.
  skyAmbient: { value: Color };
  // Directional horizon sky irradiance towards and away from the solar azimuth.
  skySide: { value: Color };
  skyAnti: { value: Color };
  // Mean sky dome luminance (drives star / Milky Way / planet / meteor contrast threshold).
  skyLuminance: number;
}
