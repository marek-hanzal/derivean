#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "world/CameraDisplayTransform.slang"
#include "thermal-globe/ThermalGlobeExposure.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
#endif

[shader("fragment")]
float4 fsMain(PlanetSurfaceVertexOutput input) : SV_Target {
    if (input.terrainRegion != 0u) {
        const uint firstPlane = (input.terrainRegion - 1u) * 6u;
        for (uint edge = 0u; edge < 6u; ++edge) {
            const float4 plane = uniforms.regionalBoundaries[firstPlane + edge];
            if (plane.w == 0.0) break;
            const float distance = dot(plane.xy, input.materialCoordinatesMeters.xz) + plane.z;
            // Match the stable regional tie break on an exact shared edge.
            if (distance > 0.0 || (distance == 0.0 && uint(plane.w) < input.terrainRegion)) discard;
        }
    }
    const float sunlight = saturate(dot(normalize(input.radialNormal), uniforms.localSunAndCellsPerSide.xyz));
    const float3 reflected = float3(0.88, 0.89, 0.92) * (0.034 + 0.33 * sunlight);
    uint region = uint(input.materialRegion);
    const float width = uniforms.patchGeometry.x;
    if (uniforms.surfaceGrid.w == 0u && width > 0.0 && input.heatingCoordinates.z > 0.0) {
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
        thermalRadiance = uniforms.shearCarrierEmission.xyz;
    } else if (region != 0u) {
        thermalRadiance = uniforms.patchColumns[region - 1u].xyz;
    }
    const float3 emission = compressThermalGlobeHighlights(thermalRadiance);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float3 voxelsPerMeter = float3(uniforms.surfaceGrid.z, uniforms.regionalGeometry.y, uniforms.surfaceGrid.z);
    const uint2 originCells = uniforms.surfaceGrid.w == 1u ? uint2(0u) : uniforms.surfaceGrid.xy;
    const float grain = surfaceVoxelGain(input.materialCoordinatesMeters * voxelsPerMeter, originCells, input.wallGrain != 0u);
    return float4(encodeLinearToSrgb(saturate(displayLinear * grain)), 1.0);
}
