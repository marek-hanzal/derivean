// Shared planetary gnomonic chart projection, octahedral normal decoding (Cigolle et al. 2014), and continuous 13-class
// surface matter weight decomposition shared bit-for-bit across Band A Sparse SDF, Band B/C GPU Meshlets, GPU Fluid,
// and Cascade Shadow Passes.
#pragma once

#include "chart-projection/PlanetChartGeometry.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "surface-matter/SurfaceMatterClassTable.slang"

struct TerrainDepthOnlyVertexOutput {
    precise float4 clipPosition : SV_Position;
};

// Decodes a 3D chart-space unit normal from its float32 octahedral projection (Cigolle et al. 2014; docs/credits.md).
float3 decodeOctahedralChartUnitNormal(float2 encodedNormal) {
    float3 normal = float3(encodedNormal.x, 1.0 - abs(encodedNormal.x) - abs(encodedNormal.y), encodedNormal.y);
    if (normal.y < 0.0) {
        const float2 folded = (1.0 - abs(normal.zx)) * float2(normal.x >= 0.0 ? 1.0 : -1.0,
                                                              normal.z >= 0.0 ? 1.0 : -1.0);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    return normalize(normal);
}

// Cancellation-free gnomonic projection shared bit-for-bit across depth-only, visibility, GPU meshlets, and Sparse SDF.
float3 projectPlanetChartPointToEyeRelativeMeters(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                                  float elevationMeters, out float3 outwardUnitOut) {
    const float3 anchorPointMeters = projectPlanetChartPointToAnchorMeters(
        uniforms.eyeMetersAndRadius.w, chartMeters, elevationMeters, outwardUnitOut);
    return anchorPointMeters - uniforms.eyeMetersAndRadius.xyz;
}

TerrainDepthOnlyVertexOutput buildTerrainDepthOnlyVertexOutput(PlanetSurfaceUniforms uniforms, float2 chartMeters,
                                                               float elevationMeters) {
    float3 unusedOutwardUnit;
    const float3 eyeRelativePointMeters =
        projectPlanetChartPointToEyeRelativeMeters(uniforms, chartMeters, elevationMeters, unusedOutwardUnit);
    TerrainDepthOnlyVertexOutput output;
    output.clipPosition = mul(uniforms.viewProjection, float4(eyeRelativePointMeters, 1.0));
    return output;
}

// Uniform 11-lane partition-of-unity microstructure basis table indexed by SurfaceMatterOpticalRow.fallbackMicrostructureLane.
struct SurfaceMicrostructureLaneWeights {
    float4 primarySurface;
    float4 cryosphereAndSand;
    float4 bedrockLithology;
};

static const SurfaceMicrostructureLaneWeights surfaceMicrostructureLaneWeightTable[11] = {
    { float4(1.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0), float4(1.0, 0.0, 0.0, 0.0) }, // 0: felsic crystalline
    { float4(1.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 1.0, 0.0, 0.0) }, // 1: clastic stratified
    { float4(1.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 1.0, 0.0) }, // 2: mafic/metallic fractured
    { float4(1.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 1.0) }, // 3: carbonate layered
    { float4(1.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 1.0), float4(0.0, 0.0, 0.0, 0.0) }, // 4: evaporite crust
    { float4(0.0, 1.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0) }, // 5: clastic scree/cobble
    { float4(0.0, 0.0, 1.0, 0.0), float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0) }, // 6: soil/clay/laterite
    { float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 1.0, 0.0), float4(0.0, 0.0, 0.0, 0.0) }, // 7: aeolian sand
    { float4(0.0, 0.0, 0.0, 1.0), float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0) }, // 8: organic turf/peat
    { float4(0.0, 0.0, 0.0, 0.0), float4(1.0, 0.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0) }, // 9: snow/firn
    { float4(0.0, 0.0, 0.0, 0.0), float4(0.0, 1.0, 0.0, 0.0), float4(0.0, 0.0, 0.0, 0.0) }, // 10: glacial blue ice
};

// Decomposes a discrete 5-bit surface matter class (0..27) uniformly via data table (zero per-material branches).
void accumulateSurfaceMatterClassWeights(uint matterClass, float weight, inout float4 primarySurfaceWeights,
                                         inout float4 cryosphereAndSandWeights,
                                         inout float4 bedrockLithologyWeights) {
    if (weight <= 0.0) {
        return;
    }
    const SurfaceMatterOpticalRow opticalRow = lookupSurfaceMatterOpticalRow(matterClass);
    const SurfaceMicrostructureLaneWeights lane =
        surfaceMicrostructureLaneWeightTable[min(opticalRow.fallbackMicrostructureLane, 10u)];
    primarySurfaceWeights += lane.primarySurface * weight;
    cryosphereAndSandWeights += lane.cryosphereAndSand * weight;
    bedrockLithologyWeights += lane.bedrockLithology * weight;
}
