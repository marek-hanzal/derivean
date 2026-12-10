#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceFaceCoordinates.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfaceVoxelGrid.slang"
#include "world/CameraDisplayTransform.slang"
#include "thermal-globe/ThermalGlobeExposure.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(PlanetSurfaceVertexOutput input) : SV_Target {
    // A wall's normal can face a Sun occluded by the planet. Test the radial horizon first.
    const float sunlight = input.solarAltitudeSine > 0.0 ?
        saturate(dot(normalize(input.radialNormal), uniforms.localSunAndCellsPerSide.xyz)) : 0.0;
    const float3 reflected = float3(0.88, 0.89, 0.92) * (0.034 + 0.33 * sunlight * uniforms.emissionRadianceAndSolarIrradianceScale.w);
    const float3 emission = compressThermalGlobeHighlights(uniforms.emissionRadianceAndSolarIrradianceScale.xyz);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float3 voxelCoordinates = input.materialCoordinatesMeters * float(uniforms.surfaceGrid.z);
    const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.materialFaceAxis);
    const float grain = surfaceVoxelGain(voxelCoordinates, faceCoordinates, uniforms.surfaceGrid.xy, input.materialFaceAxis);
    float3 color = encodeLinearToSrgb(saturate(displayLinear * grain));
    if (uniforms.voxelGridVisible != 0u) {
        color *= 1.0 - 0.22 * evaluateSurfaceVoxelGrid(faceCoordinates);
    }
    return float4(color, 1.0);
}
