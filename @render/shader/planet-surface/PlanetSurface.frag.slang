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
    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 sunDirection = uniforms.localEclipseGeometry.sunCenterAndRadius.w > 0.0 ?
        normalize(uniforms.localEclipseGeometry.sunCenterAndRadius.xyz - input.planetCenteredPosition) :
        uniforms.localSunAndCellsPerSide.xyz;
    // A wall's normal can face a Sun occluded by the planet. Test the radial horizon first.
    float sunlight = dot(radialUp, sunDirection) > 0.0 ? saturate(dot(normalize(input.radialNormal), sunDirection)) : 0.0;
    if (sunlight > 0.0 && uniforms.regionalGeometry.y != 0u) {
        sunlight *= evaluatePlanetSolarVisibility(input.planetCenteredPosition, radialUp, uniforms.localEclipseGeometry);
    }
    const float3 reflected = float3(0.88, 0.89, 0.92) * (0.034 + 0.33 * sunlight * uniforms.emissionRadianceAndSolarIrradianceScale.w);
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
    float3 thermalRadiance = uniforms.emissionRadianceAndSolarIrradianceScale.xyz;
    const uint liquidFixtureRegion = 10u;
    const uint firstFixtureCellRegion = liquidFixtureRegion + 1u;
    const uint firstCutawayCellRegion = firstFixtureCellRegion + 16u;
    const bool liquidCutaway = region >= firstCutawayCellRegion;
    if (region == liquidFixtureRegion) {
        thermalRadiance = uniforms.liquidFixtureEmission.xyz;
    } else if (region >= firstFixtureCellRegion) {
        const uint firstRegion = liquidCutaway ? firstCutawayCellRegion : firstFixtureCellRegion;
        thermalRadiance = uniforms.fixtureCellEmissions[region - firstRegion].xyz;
    } else if (region != 0u) {
        thermalRadiance = uniforms.patchColumns[region - 1u].xyz;
    }
    const float3 emission = compressThermalGlobeHighlights(thermalRadiance);
    const float3 displayLinear = applyAgxToneMapping(reflected + emission, 0.94);
    const float3 voxelsPerMeter = float3(uniforms.surfaceGrid.z, input.materialLayersPerMeter, uniforms.surfaceGrid.z);
    const uint2 originCells = uniforms.surfaceGrid.w == 1u ? uint2(0u) : uniforms.surfaceGrid.xy;
    const float3 voxelCoordinates = input.materialCoordinatesMeters * voxelsPerMeter;
    const float2 faceCoordinates = readSurfaceFaceCoordinates(voxelCoordinates, input.materialFaceAxis);
    const float grain = surfaceVoxelGain(voxelCoordinates, faceCoordinates, originCells, input.materialFaceAxis);
    float3 color = encodeLinearToSrgb(saturate(displayLinear * grain));
    const float cutawayDisplayShade = 0.64;
    if (liquidCutaway) color *= cutawayDisplayShade;
    if (uniforms.voxelGridVisible != 0u) {
        color *= 1.0 - 0.22 * evaluateSurfaceVoxelGrid(faceCoordinates);
    }
    return float4(color, 1.0);
}
