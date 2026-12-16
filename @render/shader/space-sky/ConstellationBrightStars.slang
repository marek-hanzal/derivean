#pragma once

#include "space-sky/ConstellationBrightStarCatalog.slang"

// Evaluates the 94 real J2000 Hipparcos/BSC5 constellation bright stars in IAU Galactic space
// via an O(1) 6x8x8 cubemap lookup table (80.2% of sky cells are empty and exit with zero dot products).
// Uses algebraic Moffat PSF (beta=1.5 via rsqrt) and Chebyshev cos(3*theta)^2 6-lobe diffraction
// (zero atan2, zero cos, zero pow) to keep shader register pressure minimal and GPU cost < 0.02 ms.

struct ConstellationBrightStarSample {
    float3 radiance;
    float proceduralSuppression;
};

uint computeConstellationCubemapCellIndex(float3 unitGalactic) {
    const float3 absoluteDirection = abs(unitGalactic);
    uint faceIdentifier;
    float2 faceCoordinates;
    if (absoluteDirection.x >= absoluteDirection.y && absoluteDirection.x >= absoluteDirection.z) {
        faceIdentifier = unitGalactic.x >= 0.0 ? 0u : 1u;
        faceCoordinates = float2(faceIdentifier == 0u ? -unitGalactic.z : unitGalactic.z, unitGalactic.y) /
                          max(absoluteDirection.x, 1.0e-6);
    } else if (absoluteDirection.y >= absoluteDirection.z) {
        faceIdentifier = unitGalactic.y >= 0.0 ? 2u : 3u;
        faceCoordinates = float2(unitGalactic.x, faceIdentifier == 2u ? -unitGalactic.z : unitGalactic.z) /
                          max(absoluteDirection.y, 1.0e-6);
    } else {
        faceIdentifier = unitGalactic.z >= 0.0 ? 4u : 5u;
        faceCoordinates = float2(faceIdentifier == 4u ? unitGalactic.x : -unitGalactic.x, unitGalactic.y) /
                          max(absoluteDirection.z, 1.0e-6);
    }
    const uint cellX = min(7u, uint(max(0.0, (faceCoordinates.x * 0.5 + 0.5) * 8.0)));
    const uint cellY = min(7u, uint(max(0.0, (faceCoordinates.y * 0.5 + 0.5) * 8.0)));
    return faceIdentifier * 64u + cellY * 8u + cellX;
}

ConstellationBrightStarSample evaluateConstellationBrightStars(float3 unitGalactic, float pixelAngleRadians) {
    ConstellationBrightStarSample result = {};
    const uint packedSlice = constellationCubemapGridCells[computeConstellationCubemapCellIndex(unitGalactic)];
    const uint starCount = packedSlice & 15u;
    if (starCount == 0u) {
        return result;
    }

    const float safePixelAngle = max(pixelAngleRadians, 1.0e-5);
    const float haloCutoffPixels = clamp(0.0044 / safePixelAngle, 3.0, 6.2);
    const float searchRadiusRadians = min(0.014, max(0.0068, haloCutoffPixels * safePixelAngle));
    const float searchCosineThreshold = 1.0 - 0.5 * searchRadiusRadians * searchRadiusRadians;
    const uint firstEntry = packedSlice >> 4u;

    for (uint entryOffset = 0u; entryOffset < starCount; ++entryOffset) {
        const ConstellationCatalogStar catalogStar =
            constellationCatalogStars[constellationCellStarIndices[firstEntry + entryOffset]];
        const float3 starDirection = catalogStar.galacticDirectionAndWeight.xyz;
        const float alignment = dot(unitGalactic, starDirection);
        if (alignment < searchCosineThreshold) {
            continue;
        }

        const float3 tangentOffset = unitGalactic - starDirection * alignment;
        const float angularDistance = length(tangentOffset);
        result.proceduralSuppression =
            max(result.proceduralSuppression, 1.0 - smoothstep(0.0032, 0.0062, angularDistance));

        const float radialPixels = angularDistance / safePixelAngle;
        if (radialPixels >= haloCutoffPixels) {
            continue;
        }

        const float perceptualWeight = catalogStar.galacticDirectionAndWeight.w;
        const float normalizedCutoff = saturate(radialPixels / haloCutoffPixels);
        const float radialTail = 1.0 - normalizedCutoff * normalizedCutoff;
        const float smoothWindow = radialTail * radialTail;
        const float coreSigmaPixels = max(0.64, (0.00055 + 0.00028 * perceptualWeight) / safePixelAngle);
        const float coreRatio = radialPixels / coreSigmaPixels;
        const float coreWeight = exp(-0.5 * coreRatio * coreRatio);
        const float moffatScalePixels = max(1.05, (0.00095 + 0.00058 * perceptualWeight) / safePixelAngle);
        const float moffatRatio = radialPixels / moffatScalePixels;
        const float moffatBase = 1.0 + moffatRatio * moffatRatio;
        const float moffatSkirt =
            (0.16 + 0.08 * perceptualWeight) * smoothWindow * rsqrt(moffatBase) / moffatBase;

        float ocularGlint = 0.0;
        const float glintWeight = catalogStar.peakRadianceAndGlintWeight.w;
        if (glintWeight > 0.0 && radialPixels > 0.35 && angularDistance > 1.0e-6) {
            const float horizontalLengthSquared =
                starDirection.x * starDirection.x + starDirection.y * starDirection.y;
            const float cosineAzimuth = horizontalLengthSquared > 0.04
                ? clamp((tangentOffset.y * starDirection.x - tangentOffset.x * starDirection.y) *
                        rsqrt(horizontalLengthSquared) / angularDistance, -1.0, 1.0)
                : clamp(tangentOffset.x / angularDistance, -1.0, 1.0);
            // Chebyshev identity: 0.5 + 0.5 * cos(6*theta) = cos(3*theta)^2 = (4*u^3 - 3*u)^2.
            const float cosineTriple = cosineAzimuth * (4.0 * cosineAzimuth * cosineAzimuth - 3.0);
            float lobe = cosineTriple * cosineTriple;
            lobe *= lobe;
            lobe *= lobe;
            lobe *= lobe;
            const float spikeEnvelope =
                exp(-radialPixels / (moffatScalePixels * 2.1)) * smoothstep(0.45, 1.35, radialPixels);
            ocularGlint = 0.042 * glintWeight * lobe * spikeEnvelope * smoothWindow;
        }

        result.radiance += catalogStar.peakRadianceAndGlintWeight.rgb * (coreWeight + moffatSkirt + ocularGlint);
    }

    return result;
}
