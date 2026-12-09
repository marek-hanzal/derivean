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
    const float sunlight = saturate(dot(normalize(input.radialNormal), uniforms.localSunAndCellsPerSide.xyz));
    const float3 reflected = float3(0.88, 0.89, 0.92) * (0.034 + 0.33 * sunlight);
    float material = input.materialRegion;
    if (uniforms.surfaceGrid.w == 0u && uniforms.westEmissionAndColumnWidth.w > 0.0 && input.heatingCoordinates.z > 0.0) {
        const float width = uniforms.westEmissionAndColumnWidth.w;
        const float2 coordinate = input.heatingCoordinates.xy / input.heatingCoordinates.z;
        if (coordinate.x >= -width && coordinate.x < width && coordinate.y >= -0.5 * width && coordinate.y < 0.5 * width) {
            const bool west = coordinate.x < 0.0;
            const float top = west ? uniforms.voxelColumnElevations.y : uniforms.voxelColumnElevations.z;
            // Faces drawn from the voxel mesh replace this part of the reference shell.
            if (top != uniforms.voxelColumnElevations.x) discard;
            material = west ? 1.0 : 2.0;
        }
    }
    const float3 thermalRadiance = material == 1.0 ? uniforms.westEmissionAndColumnWidth.xyz :
        material == 2.0 ? uniforms.eastEmission.xyz : uniforms.emissionRadiance.xyz;
    const float3 emission = compressThermalGlobeHighlights(thermalRadiance);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float grain = surfaceCellGain(input.chartMeters, input.wallGrain != 0u ?
        uint3(0u, 0u, uniforms.surfaceGrid.z) : uniforms.surfaceGrid.xyz);
    return float4(encodeLinearToSrgb(saturate(displayLinear * grain)), 1.0);
}
