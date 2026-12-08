#include "simulation/surface/HorizonSeamMorph.slang"
// Depth-only CSM shader for coarse D1..D3 shared-corner heightfields and the live D3 Delaunay collar.
#include "simulation/SurfaceColumnElevation.slang"
#include "simulation/SurfaceCellState.slang"

#include "simulation/surface/HorizonSeamTriangle.slang"
#include "simulation/surface/SurfaceCurvature.slang"
#include "simulation/surface/HorizonSeamSampling.slang"

#include "simulation/planet/PlanetCellState.slang"

struct ShadowVertexUniforms {
    float4x4 lightViewProjectionMatrix;
    float4 domainParameters;       // x = spacing, y = refDepth, w = planetRadius
    float4 remainderAndSeamParams; // x = remEast, y = remNorth, z = planetRefFluidDepth
    float4 innerExclusionBounds;   // x = minEast, y = maxEast, z = minWorldSouth, w = maxWorldSouth
    uint domainIndex;
    uint cellStride;
    uint startEastCell;
    uint startNorthCell;
    uint quadCountEast;
    uint quadCountNorth;
    uint horizonSeamTriangleCount;
    uint innerExclusionEnabled;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<ShadowVertexUniforms> uniforms : register(b0, space1);
StructuredBuffer<SurfaceCellState> surfaceStates : register(t0, space0);
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles : register(t1, space0);
StructuredBuffer<PlanetCellState> planetCellStates : register(t2, space0);
#else
ConstantBuffer<ShadowVertexUniforms> uniforms;
StructuredBuffer<SurfaceCellState> surfaceStates;
StructuredBuffer<HorizonSeamTriangle> horizonSeamTriangles;
StructuredBuffer<PlanetCellState> planetCellStates;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

float evaluateLivePlanetDelaunayElevationMeters(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float planetRefDepthMeters,
    uint triangleCount
) {
    const float3 direction = projectHorizonOffsetToUnitDirection(
        localEastMeters, localNorthMeters, planetRadiusMeters, false
    );
    const HorizonSeamSample sample = findHorizonSeamSample(horizonSeamTriangles, triangleCount, direction);
    const PlanetCellState s0 = planetCellStates[sample.cellIndices.x];
    const PlanetCellState s1 = planetCellStates[sample.cellIndices.y];
    const PlanetCellState s2 = planetCellStates[sample.cellIndices.z];
    const float e0 = computePlanetarySurfaceColumnElevationMeters(
        s0.substrateAndMaterial.x, s0.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e1 = computePlanetarySurfaceColumnElevationMeters(
        s1.substrateAndMaterial.x, s1.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e2 = computePlanetarySurfaceColumnElevationMeters(
        s2.substrateAndMaterial.x, s2.depthAndMomentum.x, planetRefDepthMeters
    );
    return (sample.nonnegativeWeights.x * e0 + sample.nonnegativeWeights.y * e1 + sample.nonnegativeWeights.z * e2) * sample.inverseWeightSum;
}

float sampleColumnCurvedHeight(int eastCell, int northCell) {
    const uint ce = uint(clamp(eastCell, 0, 511));
    const uint cn = uint(clamp(northCell, 0, 511));
    const uint flatIndex = uniforms.domainIndex * kCellsPerDomain + cn * kDomainDimension + ce;
    const SurfaceCellState state = surfaceStates[flatIndex];

    const float spacing = uniforms.domainParameters.x;
    const float refDepth = uniforms.domainParameters.y;
    const float planetRadius = uniforms.domainParameters.w;
    const float remEast = uniforms.remainderAndSeamParams.x;
    const float remNorth = uniforms.remainderAndSeamParams.y;
    const float planetRefDepth = uniforms.remainderAndSeamParams.z;

    float rawElevationOffset = computeLocalSurfaceColumnElevationMeters(
        uniforms.domainIndex, state.substrateAndMaterial.x, state.depthMomentumTemperature.x,
        refDepth, state.precisionAndThermodynamics.w, planetRefDepth
    );

    const float halfSpan = 256.0 * spacing;
    const float domainLocalEast = (float(ce) + 0.5) * spacing - halfSpan;
    const float domainLocalNorth = (float(cn) + 0.5) * spacing - halfSpan;
    const float centerEast = domainLocalEast - remEast;
    const float centerNorth = domainLocalNorth - remNorth;

    if (uniforms.domainIndex == 3u && uniforms.horizonSeamTriangleCount > 0u) {
        const float domainEdgeRadius = max(abs(domainLocalEast), abs(domainLocalNorth));
        if (domainEdgeRadius > horizonSeamMorphStartMeters) {
            const float smoothMorph = computeHorizonSeamMorphWeight(domainEdgeRadius);
            const float planetElev = evaluateLivePlanetDelaunayElevationMeters(
                centerEast,
                centerNorth,
                planetRadius,
                planetRefDepth,
                uniforms.horizonSeamTriangleCount
            );
            rawElevationOffset = lerp(rawElevationOffset, planetElev, smoothMorph);
        }
    }

    const float curvatureDrop = computeCurvatureDropMeters(centerEast, centerNorth, planetRadius);
    return rawElevationOffset - curvatureDrop;
}

struct VertexOutput {
    float4 clipPosition : SV_Position;
};

[shader("vertex")]
VertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    VertexOutput output;
    const uint quadIndex = vertexIdentifier / 6u;
    const uint totalQuads = uniforms.quadCountEast * uniforms.quadCountNorth;
    if (quadIndex >= totalQuads) {
        output.clipPosition = float4(2.0, 2.0, 2.0, 1.0);
        return output;
    }

    const uint quadE = quadIndex % uniforms.quadCountEast;
    const uint quadN = quadIndex / uniforms.quadCountEast;
    const uint stride = uniforms.cellStride;
    const uint baseCornerE = uniforms.startEastCell + quadE * stride;
    const uint baseCornerN = uniforms.startNorthCell + quadN * stride;

    const float spacing = uniforms.domainParameters.x;
    const float halfSpan = 256.0 * spacing;
    const float remEast = uniforms.remainderAndSeamParams.x;
    const float remNorth = uniforms.remainderAndSeamParams.y;

    if (uniforms.innerExclusionEnabled != 0u) {
        const float minEast = float(baseCornerE) * spacing - halfSpan - remEast;
        const float maxEast = float(min(baseCornerE + stride, 512u)) * spacing - halfSpan - remEast;
        const float minNorth = float(baseCornerN) * spacing - halfSpan - remNorth;
        const float maxNorth = float(min(baseCornerN + stride, 512u)) * spacing - halfSpan - remNorth;
        const float minWorldSouth = -maxNorth;
        const float maxWorldSouth = -minNorth;
        if (minEast >= uniforms.innerExclusionBounds.x &&
            maxEast <= uniforms.innerExclusionBounds.y &&
            minWorldSouth >= uniforms.innerExclusionBounds.z &&
            maxWorldSouth <= uniforms.innerExclusionBounds.w) {
            output.clipPosition = float4(2.0, 2.0, 2.0, 1.0);
            return output;
        }
    }

    static const uint kQuadCornerLookup[6] = {0u, 1u, 2u, 0u, 2u, 3u};
    const uint cornerIndex = kQuadCornerLookup[vertexIdentifier % 6u];
    const uint cornerE = min(baseCornerE + ((cornerIndex == 1u || cornerIndex == 2u) ? stride : 0u), 512u);
    const uint cornerN = min(baseCornerN + ((cornerIndex == 2u || cornerIndex == 3u) ? stride : 0u), 512u);

    const float worldEast = float(cornerE) * spacing - halfSpan - remEast;
    const float worldNorth = float(cornerN) * spacing - halfSpan - remNorth;
    const float worldSouth = -worldNorth;

    const int e0 = int(cornerE) - 1;
    const int e1 = int(cornerE);
    const int n0 = int(cornerN) - 1;
    const int n1 = int(cornerN);

    const float cornerHeight = 0.25 * (
        sampleColumnCurvedHeight(e0, n0) + sampleColumnCurvedHeight(e1, n0) +
        sampleColumnCurvedHeight(e0, n1) + sampleColumnCurvedHeight(e1, n1)
    );

    output.clipPosition = mul(uniforms.lightViewProjectionMatrix, float4(worldEast, cornerHeight, worldSouth, 1.0));
    return output;
}
