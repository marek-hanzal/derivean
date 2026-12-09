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
    const float sunlight = saturate(dot(normalize(input.radialNormal), uniforms.localSunAndCellsPerSide.xyz));
    const float3 reflected = float3(0.88, 0.89, 0.92) * (0.034 + 0.33 * sunlight);
    uint region = uint(input.materialRegion);
    const float width = uniforms.patchGeometry.x;
    const bool roof = uniforms.surfaceGrid.w == 0u || uniforms.surfaceGrid.w >= 3u;
    if (roof && width > 0.0 && input.heatingCoordinates.z > 0.0) {
        const float halfExtent = uniforms.patchGeometry.y;
        const float2 coordinate = input.heatingCoordinates.xy / input.heatingCoordinates.z;
        if (all(coordinate >= -halfExtent) && all(coordinate < halfExtent)) {
            const int side = int(uniforms.patchGeometry.w);
            const int2 cell = min(int2(side - 1), int2(floor((coordinate + halfExtent) / width)));
            region = uint(1 + cell.y * side + cell.x);
            // Faces drawn from the voxel mesh replace this part of the reference shell.
            if (uniforms.patchColumns[region - 1u].w != input.terrainElevation) discard;
        }
    }
    float3 thermalRadiance = uniforms.emissionRadiance.xyz;
    if (region == 10u) {
        thermalRadiance = uniforms.liquidFixtureEmission.xyz;
    } else if (region != 0u) {
        thermalRadiance = uniforms.patchColumns[region - 1u].xyz;
    }
    const float3 emission = compressThermalGlobeHighlights(thermalRadiance);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float3 voxelsPerMeter = float3(uniforms.surfaceGrid.z, uniforms.regionalGeometry.y, uniforms.surfaceGrid.z);
    const uint2 originCells = uniforms.surfaceGrid.w == 1u ? uint2(0u) : uniforms.surfaceGrid.xy;
    const float3 voxelCoordinates = input.materialCoordinatesMeters * voxelsPerMeter;
    const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.materialFaceAxis);
    const float grain = surfaceVoxelGain(voxelCoordinates, faceCoordinates, originCells, input.materialFaceAxis);
    float3 color = encodeLinearToSrgb(saturate(displayLinear * grain));
    if (uniforms.voxelGridVisible != 0u) {
        color *= 1.0 - 0.22 * evaluateSurfaceVoxelGrid(faceCoordinates);
    }
    return float4(color, 1.0);
}
