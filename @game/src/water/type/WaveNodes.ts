import type { DataTexture, UniformNode, Vector3, Vector4 } from "three/webgpu";

// Shared GPU uniform & wave-table contract read by `sheetSurface`, `voxelWaterSurface`, and `underwater`.
// `waveTable` is a 16x2 RGBA32F DataTexture:
//   row 0, x=0..5  : Gerstner component (dirX, dirZ, amplitude, wavenumber k)
//   row 1, x=0..5  : Gerstner component (speed, steepness Q, phase, 0)
//   row 0, x=8..15 : WaveImpulse (originX, originZ, startTime, amplitude)
//   row 1, x=8..15 : WaveImpulse (wavelength, speed, damping, kind)
export interface WaveNodes {
  waveTable: DataTexture;
  // (timeSec, tideHeightM, windSpeedMS, seaLevelM)
  waveMeta: UniformNode<"vec4", Vector4>;
  // (significantHeightM, springNeap, rainIntensity, impulseCount)
  waveStats: UniformNode<"vec4", Vector4>;
  // Render floating-origin offset (origin.x, origin.y, origin.z, eyeDepthCenter)
  waveOrigin: UniformNode<"vec4", Vector4>;
  // Authoritative C++ Beer-Lambert spectral absorption k(R,G,B) in 1/m from local water chemistry
  waterAbsorb: UniformNode<"vec3", Vector3>;
  // Authoritative C++ dark volume back-scatter albedo (R,G,B) from temperature/chlorophyll/sediment/minerals
  waterScatter: UniformNode<"vec3", Vector3>;
}
