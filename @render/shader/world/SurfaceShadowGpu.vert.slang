// Cohesive depth-only terrain caster for cascade coverage, shared-corner surface heights, and D3 collar morph.
// Reads authoritative GPU surface columns for local shadows (270 lines).
#include "world/SurfaceGeometryCommon.slang"
#include "simulation/SurfaceColumnElevation.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
    float4 precisionAndThermodynamics;
};

struct HorizonSeamTriangle {
    float4 dualBasis0AndCell0Bits;
    float4 dualBasis1AndCell1Bits;
    float4 dualBasis2AndCell2Bits;
};

struct PlanetCellState {
    float4 depthAndMomentum;
    float4 thermalAndRates;
    float4 substrateAndMaterial;
    float4 radiativeBudget;
    float4 doubleSingleLow;
    float4 interiorThermalState;
    float4 interiorEnergyLedger;
};

struct ShadowVertexUniforms {
    float4x4 lightViewProjectionMatrix;
    float4 domainParameters;       // x = spacing, y = refDepth, z = verticalQuantization, w = planetRadius
    float4 remainderAndSeamParams; // x = remEast, y = remNorth, z = planetRefFluidDepth, w = d0HalfSpan
    float4 innerExclusionBounds;   // x = minEast, y = maxEast, z = minWorldSouth, w = maxWorldSouth
    uint domainIndex;
    uint cellStride;
    uint startEastCell;
    uint startNorthCell;
    uint quadCountEast;
    uint quadCountNorth;
    uint horizonSeamTriangleCount;
    uint innerExclusionEnabled;
    uint4 rigidSurfaceMaterialSlots;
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

float computeCurvatureDropMeters(float centerEastMeters, float centerNorthMeters, float planetRadiusMeters) {
    const float d2 = centerEastMeters * centerEastMeters + centerNorthMeters * centerNorthMeters;
    return (d2 / (2.0 * planetRadiusMeters)) *
           (1.0 - d2 / (12.0 * planetRadiusMeters * planetRadiusMeters));
}

float evaluateLivePlanetDelaunayElevationMeters(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float planetRefDepthMeters,
    uint triangleCount
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float theta = distanceMeters / radius;
    const float sinc = (theta > 1.0e-4) ? (sin(theta) / theta) : (1.0 - (theta * theta) * (1.0 / 6.0));
    const float halfSin = sin(0.5 * theta);
    const float3 pEnu = float3(
        (localEastMeters / radius) * sinc,
        (localNorthMeters / radius) * sinc,
        1.0 - 2.0 * halfSin * halfSin
    );

    uint bestTriangle = 0u;
    float bestMinWeight = -1.0e30;
    float bestW0 = 1.0;
    float bestW1 = 0.0;
    float bestW2 = 0.0;
    for (uint triIdx = 0u; triIdx < triangleCount; ++triIdx) {
        const HorizonSeamTriangle tri = horizonSeamTriangles[triIdx];
        const float w0 = dot(pEnu, tri.dualBasis0AndCell0Bits.xyz);
        const float w1 = dot(pEnu, tri.dualBasis1AndCell1Bits.xyz);
        const float w2 = dot(pEnu, tri.dualBasis2AndCell2Bits.xyz);
        const float minW = min(w0, min(w1, w2));
        if (minW > bestMinWeight) {
            bestMinWeight = minW;
            bestTriangle = triIdx;
            bestW0 = w0;
            bestW1 = w1;
            bestW2 = w2;
            if (minW >= -1.0e-5) {
                break;
            }
        }
    }

    const HorizonSeamTriangle matched = horizonSeamTriangles[bestTriangle];
    const float cw0 = max(bestW0, 0.0);
    const float cw1 = max(bestW1, 0.0);
    const float cw2 = max(bestW2, 0.0);
    const float invSum = 1.0 / max(cw0 + cw1 + cw2, 1.0e-12);

    const PlanetCellState s0 = planetCellStates[asuint(matched.dualBasis0AndCell0Bits.w)];
    const PlanetCellState s1 = planetCellStates[asuint(matched.dualBasis1AndCell1Bits.w)];
    const PlanetCellState s2 = planetCellStates[asuint(matched.dualBasis2AndCell2Bits.w)];
    const float e0 = computePlanetarySurfaceColumnElevationMeters(
        s0.substrateAndMaterial.x, s0.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e1 = computePlanetarySurfaceColumnElevationMeters(
        s1.substrateAndMaterial.x, s1.depthAndMomentum.x, planetRefDepthMeters
    );
    const float e2 = computePlanetarySurfaceColumnElevationMeters(
        s2.substrateAndMaterial.x, s2.depthAndMomentum.x, planetRefDepthMeters
    );
    return (cw0 * e0 + cw1 * e1 + cw2 * e2) * invSum;
}

struct ShadowColumnHeights {
    float elevation;
    float continuous;
    float stepped;
    bool usesRigidBlocks;
};

ShadowColumnHeights sampleCellCurvedHeights(int eastCell, int northCell) {
    const uint ce = uint(clamp(eastCell, 0, 511));
    const uint cn = uint(clamp(northCell, 0, 511));
    const uint flatIndex = uniforms.domainIndex * kCellsPerDomain + cn * kDomainDimension + ce;
    const SurfaceCellState state = surfaceStates[flatIndex];

    const float spacing = uniforms.domainParameters.x;
    const float refDepth = uniforms.domainParameters.y;
    const float quantization = uniforms.domainParameters.z;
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
        if (domainEdgeRadius > 11500.0) {
            const float morphU = clamp((domainEdgeRadius - 11500.0) / (16256.0 - 11500.0), 0.0, 1.0);
            const float smoothMorph = morphU * morphU * (3.0 - 2.0 * morphU);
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

    const bool usesBlocks = usesRigidSurfaceBlocks(
        uniforms.domainIndex, state.substrateAndMaterial.y, uniforms.rigidSurfaceMaterialSlots
    );
    const float quantizedOffset = surfaceBlockElevationMeters(rawElevationOffset, quantization, usesBlocks);
    const float curvatureDrop = computeCurvatureDropMeters(centerEast, centerNorth, planetRadius);
    ShadowColumnHeights result;
    result.elevation = rawElevationOffset;
    result.continuous = rawElevationOffset - curvatureDrop;
    result.stepped = quantizedOffset - curvatureDrop;
    result.usesRigidBlocks = usesBlocks;
    return result;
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

    const ShadowColumnHeights southwest = sampleCellCurvedHeights(e0, n0);
    const ShadowColumnHeights southeast = sampleCellCurvedHeights(e1, n0);
    const ShadowColumnHeights northwest = sampleCellCurvedHeights(e0, n1);
    const ShadowColumnHeights northeast = sampleCellCurvedHeights(e1, n1);
    const float4 heights = float4(southwest.continuous, southeast.continuous, northwest.continuous, northeast.continuous);

    float cornerHeight = 0.25 * (heights.x + heights.y + heights.z + heights.w);
    if (uniforms.domainIndex == 0u) {
        const bool touchesRigidBlocks = southwest.usesRigidBlocks || southeast.usesRigidBlocks ||
            northwest.usesRigidBlocks || northeast.usesRigidBlocks;
        if (touchesRigidBlocks) {
            const float smoothMorph = surfaceBlockToSharedCornerWeight(
                float2(worldEast + remEast, worldNorth + remNorth), max(uniforms.remainderAndSeamParams.w, 1.0)
            );
            const float steppedMean = 0.25 * (southwest.stepped + southeast.stepped + northwest.stepped + northeast.stepped);
            cornerHeight = lerp(steppedMean, cornerHeight, smoothMorph);
        } else {
            const float4 elevations = float4(southwest.elevation, southeast.elevation, northwest.elevation, northeast.elevation);
            cornerHeight = canShareSurfaceCorner(elevations, max(2.0, 2.0 * spacing))
                ? averageSharedSurfaceCornerHeightMeters(heights)
                : sampleCellCurvedHeights(int(baseCornerE), int(baseCornerN)).continuous;
        }
    }

    output.clipPosition = mul(uniforms.lightViewProjectionMatrix, float4(worldEast, cornerHeight, worldSouth, 1.0));
    return output;
}
