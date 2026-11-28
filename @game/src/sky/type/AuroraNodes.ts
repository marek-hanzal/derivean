import type { UniformNode, Vector3, Vector4 } from "three/webgpu";

// Shared geomagnetic aurora uniforms owned by `AuroraVault` and read by `sheetSurface` & `voxelWaterSurface`
// so ocean waves, lakes, and rivers physically reflect the exact live 3D dipole aurora curtains.
export interface AuroraNodes {
  ecefEast: UniformNode<"vec3", Vector3>;
  ecefUp: UniformNode<"vec3", Vector3>;
  ecefSouth: UniformNode<"vec3", Vector3>;
  eyeEcefNorm: UniformNode<"vec3", Vector3>;
  dipoleNorth: UniformNode<"vec3", Vector3>;
  sunEcef: UniformNode<"vec3", Vector3>;
  // (ovalLatRad, ovalWidthRad, intensity, electronEnergyKeV)
  ovalParams: UniformNode<"vec4", Vector4>;
  // (oxygenShare, nitrogenShare, timeSec, darkMask)
  chemTime: UniformNode<"vec4", Vector4>;
}
