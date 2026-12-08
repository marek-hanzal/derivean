#pragma once

#include "simulation/surface/HorizonSeamTriangle.slang"
#include "simulation/math/AccurateSinc.slang"

struct HorizonSeamSample {
    uint3 cellIndices;
    float3 nonnegativeWeights;
    float inverseWeightSum;
};

float3 projectHorizonOffsetToUnitDirection(
    float localEastMeters, float localNorthMeters, float planetRadiusMeters, bool usesAccurateProjection
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float angleRadians = distanceMeters / radius;
    const float halfAngleRadians = 0.5 * angleRadians;
    // The shadow path retains its existing vertex approximation. Mesh and probes use the small-angle series.
    const float sineOverAngle = usesAccurateProjection
        ? computeAccurateSincGpu(angleRadians)
        : ((angleRadians > 1.0e-4) ? (sin(angleRadians) / angleRadians) : (1.0 - (angleRadians * angleRadians) * (1.0 / 6.0)));
    const float halfSine = usesAccurateProjection
        ? halfAngleRadians * computeAccurateSincGpu(halfAngleRadians)
        : sin(halfAngleRadians);
    return float3(
        (localEastMeters / radius) * sineOverAngle,
        (localNorthMeters / radius) * sineOverAngle,
        1.0 - 2.0 * halfSine * halfSine
    );
}

// Scan the uploaded Delaunay patch in order. The first containing triangle wins
// and the maximum minimum weight gives a stable closest triangle outside the patch.
HorizonSeamSample findHorizonSeamSample(
    StructuredBuffer<HorizonSeamTriangle> triangles, uint triangleCount, float3 direction
) {
    uint bestTriangleIndex = 0u;
    float bestMinimumWeight = -1.0e30;
    float3 bestWeights = float3(1.0, 0.0, 0.0);
    for (uint triangleIndex = 0u; triangleIndex < triangleCount; ++triangleIndex) {
        const HorizonSeamTriangle triangle = triangles[triangleIndex];
        const float3 weights = float3(
            dot(direction, triangle.dualBasis0AndCell0Bits.xyz),
            dot(direction, triangle.dualBasis1AndCell1Bits.xyz),
            dot(direction, triangle.dualBasis2AndCell2Bits.xyz)
        );
        const float minimumWeight = min(weights.x, min(weights.y, weights.z));
        if (minimumWeight > bestMinimumWeight) {
            bestMinimumWeight = minimumWeight;
            bestTriangleIndex = triangleIndex;
            bestWeights = weights;
            if (minimumWeight >= -1.0e-5) {
                break;
            }
        }
    }

    const HorizonSeamTriangle matchedTriangle = triangles[bestTriangleIndex];
    const float3 nonnegativeWeights = max(bestWeights, float3(0.0));
    HorizonSeamSample sample;
    sample.cellIndices = uint3(
        asuint(matchedTriangle.dualBasis0AndCell0Bits.w),
        asuint(matchedTriangle.dualBasis1AndCell1Bits.w),
        asuint(matchedTriangle.dualBasis2AndCell2Bits.w)
    );
    sample.nonnegativeWeights = nonnegativeWeights;
    sample.inverseWeightSum = 1.0 / max(nonnegativeWeights.x + nonnegativeWeights.y + nonnegativeWeights.z, 1.0e-12);
    return sample;
}
