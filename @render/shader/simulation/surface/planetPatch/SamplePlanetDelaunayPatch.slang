#pragma once

#include "simulation/surface/planetPatch/PlanetDelaunayTriangle.slang"
#include "simulation/surface/planetPatch/SurfaceDelaunaySample.slang"
#include "simulation/math/AccurateSinc.slang"
#include "simulation/PlanetSurfaceMaterialCommon.slang"
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/DoubleSingleCommon.slang"

// Evaluates the exact local spherical Delaunay triangulation at local tangent-plane meters around SurfaceAnchor (#107, #113).
// When hintTriangleIndex < patchTriangleCount, tests that triangle first for O(1) hit across adjacent stencil points.
SurfaceDelaunaySample samplePlanetDelaunayPatchHintedCommon(
    StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles,
    uint patchTriangleCount,
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    uint hintTriangleIndex
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float angularDistanceRadians = distanceMeters / radius;
    const float sincValue = computeAccurateSincGpu(angularDistanceRadians);
    const float halfAngleRadians = 0.5 * angularDistanceRadians;
    const float halfSine = halfAngleRadians * computeAccurateSincGpu(halfAngleRadians);
    const float3 pointEastNorthUp = float3(
        (localEastMeters / radius) * sincValue,
        (localNorthMeters / radius) * sincValue,
        1.0 - 2.0 * halfSine * halfSine
    );

    uint bestTriangle = 0u;
    float bestMinimumWeight = -1.0e30;
    float bestWeight0 = 1.0;
    float bestWeight1 = 0.0;
    float bestWeight2 = 0.0;
    bool foundFastHint = false;
    if (hintTriangleIndex < patchTriangleCount) {
        const PlanetDelaunayTriangle hintTriangle = planetPatchTriangles[hintTriangleIndex];
        const float weight0 = dot(pointEastNorthUp, hintTriangle.dualBasis0AndBedrock0.xyz);
        const float weight1 = dot(pointEastNorthUp, hintTriangle.dualBasis1AndBedrock1.xyz);
        const float weight2 = dot(pointEastNorthUp, hintTriangle.dualBasis2AndBedrock2.xyz);
        const float minimumWeight = min(weight0, min(weight1, weight2));
        bestMinimumWeight = minimumWeight;
        bestTriangle = hintTriangleIndex;
        bestWeight0 = weight0;
        bestWeight1 = weight1;
        bestWeight2 = weight2;
        foundFastHint = (minimumWeight >= -1.0e-5);
    }
    if (!foundFastHint) {
        for (uint triangleIndex = 0u; triangleIndex < patchTriangleCount; ++triangleIndex) {
            if (triangleIndex == hintTriangleIndex) {
                continue;
            }
            const PlanetDelaunayTriangle triangle = planetPatchTriangles[triangleIndex];
            const float weight0 = dot(pointEastNorthUp, triangle.dualBasis0AndBedrock0.xyz);
            const float weight1 = dot(pointEastNorthUp, triangle.dualBasis1AndBedrock1.xyz);
            const float weight2 = dot(pointEastNorthUp, triangle.dualBasis2AndBedrock2.xyz);
            const float minimumWeight = min(weight0, min(weight1, weight2));
            if (minimumWeight > bestMinimumWeight) {
                bestMinimumWeight = minimumWeight;
                bestTriangle = triangleIndex;
                bestWeight0 = weight0;
                bestWeight1 = weight1;
                bestWeight2 = weight2;
                if (minimumWeight >= -1.0e-5) {
                    break;
                }
            }
        }
    }

    const PlanetDelaunayTriangle matched = planetPatchTriangles[bestTriangle];
    const float clampedWeight0 = max(bestWeight0, 0.0);
    const float clampedWeight1 = max(bestWeight1, 0.0);
    const float clampedWeight2 = max(bestWeight2, 0.0);
    const float weightSum = clampedWeight0 + clampedWeight1 + clampedWeight2;
    const float inverseWeightSum = (weightSum > 1.0e-12) ? (1.0 / weightSum) : 1.0;
    const float normalizedWeight0 = clampedWeight0 * inverseWeightSum;
    const float normalizedWeight1 = clampedWeight1 * inverseWeightSum;
    const float normalizedWeight2 = clampedWeight2 * inverseWeightSum;

    const float3 sourceDepthMeters = max(matched.fluidDepth012.xyz, 0.0);
    const float3 weightedDepthMeters =
        float3(normalizedWeight0, normalizedWeight1, normalizedWeight2) * sourceDepthMeters;
    const float localThermalColumnDepth = weightedDepthMeters.x + weightedDepthMeters.y + weightedDepthMeters.z;

    // A dry sample carries zero column enthalpy and reaches the existing phase floor without division.
    // A wet sample uses the same physical depths for the denominator and the split enthalpy residuals.
    float baseTheta = 0.0;
    float residualTheta = 0.0;
    if (localThermalColumnDepth > 0.0) {
        const uint referenceCorner = weightedDepthMeters.x > 0.0 ? 0u : (weightedDepthMeters.y > 0.0 ? 1u : 2u);
        baseTheta = matched.depthEnthalpyHigh012[referenceCorner] / sourceDepthMeters[referenceCorner];
        const float residual0 = sourceDepthMeters.x > 0.0 ? computeDoubleSingleProductResidual(
            matched.depthEnthalpyHigh012.x, matched.depthEnthalpyLow012.x, sourceDepthMeters.x, baseTheta
        ) : 0.0;
        const float residual1 = sourceDepthMeters.y > 0.0 ? computeDoubleSingleProductResidual(
            matched.depthEnthalpyHigh012.y, matched.depthEnthalpyLow012.y, sourceDepthMeters.y, baseTheta
        ) : 0.0;
        const float residual2 = sourceDepthMeters.z > 0.0 ? computeDoubleSingleProductResidual(
            matched.depthEnthalpyHigh012.z, matched.depthEnthalpyLow012.z, sourceDepthMeters.z, baseTheta
        ) : 0.0;
        residualTheta = (normalizedWeight0 * residual0 + normalizedWeight1 * residual1 + normalizedWeight2 * residual2) /
            localThermalColumnDepth;
    }

    SurfaceDelaunaySample result;
    result.bedrockElevationMeters =
        normalizedWeight0 * matched.dualBasis0AndBedrock0.w +
        normalizedWeight1 * matched.dualBasis1AndBedrock1.w +
        normalizedWeight2 * matched.dualBasis2AndBedrock2.w;
    result.thermalColumnDepthMeters = localThermalColumnDepth;
    result.baseTheta = baseTheta;
    result.residualTheta = residualTheta;
    result.chemicalCrustMeters =
        normalizedWeight0 * matched.chemicalCrustMetersAndDifferentiation.x +
        normalizedWeight1 * matched.chemicalCrustMetersAndDifferentiation.y +
        normalizedWeight2 * matched.chemicalCrustMetersAndDifferentiation.z;
    result.selectedMaterialIndex = selectDominantPlanetSurfaceMaterialIndex(
        float3(bestWeight0, bestWeight1, bestWeight2), matched.vertexMaterialIndices.xyz
    );
    result.differentiationActive = matched.chemicalCrustMetersAndDifferentiation.w > 0.5;
    result.matchedTriangleIndex = bestTriangle;
    result.barycentricWeights = float3(normalizedWeight0, normalizedWeight1, normalizedWeight2);
    result.queryDirectionInAnchor = pointEastNorthUp;
    return result;
}

SurfaceDelaunaySample samplePlanetDelaunayPatchCommon(
    StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles,
    uint patchTriangleCount,
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters
) {
    return samplePlanetDelaunayPatchHintedCommon(
        planetPatchTriangles,
        patchTriangleCount,
        localEastMeters,
        localNorthMeters,
        planetRadiusMeters,
        0xFFFFFFFFu
    );
}
