// Multi-scale downsample (Mode 0) and C2 bicubic delta upsample / fine projection helpers (Modes 2, 6, 8) for
// MesoExtendedOperators.comp.slang. Strictly physical-geometric names, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "meso-evolution/MesoEffusivePhysics.slang"
#include "meso-evolution/MesoKarstDissolutionPhysics.slang"
#include "meso-evolution/MesoMassWastingPhysics.slang"
#include "meso-evolution/MesoWeatheringAndExfoliationPhysics.slang"

void executeMesoExtendedDownsample(Sampler2D sourceElevationTexture, Sampler2D sourceSurfaceMaterialTexture,
                                   Sampler2D sourceExtendedStateTexture, WTexture2D<float> destinationElevationTexture,
                                   WTexture2D<float4> destinationSurfaceMaterialTexture,
                                   WTexture2D<float4> destinationExtendedStateTexture,
                                   WTexture2D<float4> destinationTransientFlowTexture, uint2 pixelCoordinate,
                                   uint gridDimension, bool hasPriorExtendedState) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const int2 baseFineTexel = int2(pixelCoordinate) * 4;
    float elevationSum = 0.0;
    float4 materialSum = float4(0.0, 0.0, 0.0, 0.0);
    float4 extendedSum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (int offsetY = 0; offsetY < 4; ++offsetY) {
        [unroll]
        for (int offsetX = 0; offsetX < 4; ++offsetX) {
            const int2 probeTexel = baseFineTexel + int2(offsetX, offsetY);
            elevationSum += sampleGridTexelNearest(sourceElevationTexture, probeTexel, mesoEvolutionFineDimension).x;
            materialSum +=
                sampleGridTexelNearest(sourceSurfaceMaterialTexture, probeTexel, mesoEvolutionFineDimension);
            if (hasPriorExtendedState) {
                extendedSum +=
                    sampleGridTexelNearest(sourceExtendedStateTexture, probeTexel, mesoEvolutionFineDimension);
            }
        }
    }
    destinationElevationTexture.Store(pixelCoordinate, elevationSum * (1.0 / 16.0));
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, materialSum * (1.0 / 16.0));
    destinationExtendedStateTexture.Store(pixelCoordinate, extendedSum * (1.0 / 16.0));
    destinationTransientFlowTexture.Store(pixelCoordinate, float4(0.0, 0.0, 0.0, 0.0));
}

void executeMesoExtendedUpsample(Sampler2D sourceElevationTexture, Sampler2D sourceSurfaceMaterialTexture,
                                 Sampler2D sourceExtendedStateTexture, Sampler2D sourceTransientFlowTexture,
                                 Sampler2D referenceCoarseElevationTexture, Sampler2D referenceFineElevationTexture,
                                 Sampler2D referenceFineMaterialTexture, Sampler2D referenceFineExtendedStateTexture,
                                 WTexture2D<float> destinationElevationTexture,
                                 WTexture2D<float4> destinationSurfaceMaterialTexture,
                                 WTexture2D<float4> destinationExtendedStateTexture, uint passMode,
                                 uint2 pixelCoordinate, uint gridDimension, bool hasPriorExtendedState,
                                 MesoExtendedOperatorUniforms uniforms) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const float inverseSpan = 1.0 / max(float(gridDimension - 1u), 1.0);
    const float2 normalizedCoordinates = float2(pixelCoordinate) * inverseSpan;
    const int2 fineTexel = int2(pixelCoordinate);
    const float domainSpanMeters = uniforms.cellSpacingDomainWeightAndFlags.y;
    const float2 domainHorizontalMeters = texelCoordinateToWorldHorizontal(
        pixelCoordinate, gridDimension, domainSpanMeters, uniforms.worldOriginAndPlanetaryFlags.xy);
    const float edgeGuard = computeGridEdgeFade(pixelCoordinate, gridDimension, 0.474, 0.498);

    const float baseFineElevation =
        sampleGridTexelNearest(referenceFineElevationTexture, fineTexel, gridDimension).x;
    const float4 baseFineMaterial = sampleGridTexelNearest(referenceFineMaterialTexture, fineTexel, gridDimension);
    const float4 baseFineExtended =
        hasPriorExtendedState ? sampleGridTexelNearest(referenceFineExtendedStateTexture, fineTexel, gridDimension)
                              : float4(0.0, 0.0, 0.0, 0.0);
    const float4 coarseMaterial =
        sampleGridBilinear(sourceSurfaceMaterialTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
    const float4 coarseExtended =
        sampleGridBilinear(sourceExtendedStateTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
    const float4 coarseTransient =
        sampleGridBilinear(sourceTransientFlowTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
    const float4 blendedMaterial =
        float4(baseFineMaterial.x, max(lerp(baseFineMaterial.y, coarseMaterial.y, edgeGuard), 0.0),
               max(lerp(baseFineMaterial.z, coarseMaterial.z, edgeGuard), 0.0),
               max(lerp(baseFineMaterial.w, coarseMaterial.w, edgeGuard), 0.0));

    if (passMode == 2u) {
        // Isotropic 9-tap (3x3 circular Gaussian) C2 cubic B-spline filter over +-1.65 coarse texels eliminates ALL
        // cardinal AND 45-deg diagonal 512x512 cellular stair-stepping along viscous flow walls & beveled snouts!
        const float stepNormalized = 1.0 / float(mesoEvolutionCoarseDimension - 1u);
        const float filterOffset = stepNormalized * 1.65;
        const float solidCenter =
            max(sampleGridFp32Cubic(sourceExtendedStateTexture, normalizedCoordinates, mesoEvolutionCoarseDimension),
                0.0);
        const float solidEast = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                        normalizedCoordinates + float2(filterOffset, 0.0),
                                                        mesoEvolutionCoarseDimension),
                                    0.0);
        const float solidWest = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                        normalizedCoordinates - float2(filterOffset, 0.0),
                                                        mesoEvolutionCoarseDimension),
                                    0.0);
        const float solidSouth = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                         normalizedCoordinates + float2(0.0, filterOffset),
                                                         mesoEvolutionCoarseDimension),
                                     0.0);
        const float solidNorth = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                         normalizedCoordinates - float2(0.0, filterOffset),
                                                         mesoEvolutionCoarseDimension),
                                     0.0);
        const float solidSouthEast = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                             normalizedCoordinates + float2(filterOffset, filterOffset),
                                                             mesoEvolutionCoarseDimension),
                                         0.0);
        const float solidSouthWest = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                             normalizedCoordinates + float2(-filterOffset, filterOffset),
                                                             mesoEvolutionCoarseDimension),
                                         0.0);
        const float solidNorthEast = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                             normalizedCoordinates + float2(filterOffset, -filterOffset),
                                                             mesoEvolutionCoarseDimension),
                                         0.0);
        const float solidNorthWest = max(sampleGridFp32Cubic(sourceExtendedStateTexture,
                                                             normalizedCoordinates - float2(filterOffset, filterOffset),
                                                             mesoEvolutionCoarseDimension),
                                         0.0);
        const float solidifiedSmoothMeters =
            solidCenter * 0.25 + (solidEast + solidWest + solidSouth + solidNorth) * 0.125 +
            (solidSouthEast + solidSouthWest + solidNorthEast + solidNorthWest) * 0.0625;
        const float smoothedBaseElevation =
            0.20 * baseFineElevation +
            0.20 * (sampleGridTexelNearest(referenceFineElevationTexture, fineTexel + int2(6, 0), gridDimension).x +
                    sampleGridTexelNearest(referenceFineElevationTexture, fineTexel + int2(-6, 0), gridDimension).x +
                    sampleGridTexelNearest(referenceFineElevationTexture, fineTexel + int2(0, 6), gridDimension).x +
                    sampleGridTexelNearest(referenceFineElevationTexture, fineTexel + int2(0, -6), gridDimension).x);
        float finalElevationMeters = baseFineElevation;
        float finalEffusiveMeters = 0.0;
        float finalTephraMeters = 0.0;
        evaluateFineEffusiveAndTephraProjection(domainHorizontalMeters, baseFineElevation, smoothedBaseElevation,
                                                solidifiedSmoothMeters, edgeGuard, uniforms, finalElevationMeters,
                                                finalEffusiveMeters, finalTephraMeters);
        destinationElevationTexture.Store(pixelCoordinate, finalElevationMeters);
        destinationSurfaceMaterialTexture.Store(pixelCoordinate, blendedMaterial);
        destinationExtendedStateTexture.Store(
            pixelCoordinate, float4(max(baseFineExtended.x, finalEffusiveMeters),
                                    max(baseFineExtended.y, finalTephraMeters), baseFineExtended.z,
                                    baseFineExtended.w));
        return;
    }

    const float coarseDeltaMeters = sampleCoarseElevationDeltaCubic(
        sourceElevationTexture, referenceCoarseElevationTexture, normalizedCoordinates);
    if (passMode == 6u) {
        const float stepNormalized = 1.0 / float(mesoEvolutionCoarseDimension - 1u);
        const float debrisOffset = stepNormalized * 1.45;
        const float4 smoothCoarseTransient =
            coarseTransient * 0.44 +
            (sampleGridBilinear(sourceTransientFlowTexture, normalizedCoordinates + float2(debrisOffset, 0.0),
                                mesoEvolutionCoarseDimension) +
             sampleGridBilinear(sourceTransientFlowTexture, normalizedCoordinates - float2(debrisOffset, 0.0),
                                mesoEvolutionCoarseDimension) +
             sampleGridBilinear(sourceTransientFlowTexture, normalizedCoordinates + float2(0.0, debrisOffset),
                                mesoEvolutionCoarseDimension) +
             sampleGridBilinear(sourceTransientFlowTexture, normalizedCoordinates - float2(0.0, debrisOffset),
                                mesoEvolutionCoarseDimension)) *
                0.14;
        float finalElevationMeters = baseFineElevation;
        float massWastingMaskMeters = 0.0;
        evaluateFineLandslideReliefProjection(domainHorizontalMeters, baseFineElevation, coarseDeltaMeters,
                                              smoothCoarseTransient, edgeGuard, uniforms, finalElevationMeters,
                                              massWastingMaskMeters);
        destinationElevationTexture.Store(pixelCoordinate, finalElevationMeters);
        destinationSurfaceMaterialTexture.Store(pixelCoordinate, blendedMaterial);
        destinationExtendedStateTexture.Store(
            pixelCoordinate, float4(baseFineExtended.x, baseFineExtended.y, baseFineExtended.z,
                                    max(baseFineExtended.w, massWastingMaskMeters)));
        return;
    }

    destinationElevationTexture.Store(pixelCoordinate, max(baseFineElevation + coarseDeltaMeters * edgeGuard, 16.0));
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, blendedMaterial);
    destinationExtendedStateTexture.Store(
        pixelCoordinate, float4(max(baseFineExtended.x, coarseExtended.x * edgeGuard),
                                max(baseFineExtended.y, coarseExtended.y * edgeGuard),
                                max(baseFineExtended.z, coarseExtended.z * edgeGuard),
                                max(baseFineExtended.w, coarseExtended.w * edgeGuard)));
}

void executeFreezeThawAndExfoliationMode(Sampler2D referenceCoarseElevationTexture,
                                         Sampler2D referenceFineElevationTexture,
                                         Sampler2D sourceTransientFlowTexture,
                                         WTexture2D<float> destinationElevationTexture,
                                         WTexture2D<float4> destinationSurfaceMaterialTexture,
                                         WTexture2D<float4> destinationExtendedStateTexture,
                                         WTexture2D<float4> destinationTransientFlowTexture, uint2 pixelCoordinate,
                                         int2 centerTexel, uint gridDimension, float cellSpacingMeters,
                                         float2 domainHorizontalMeters, float centerElevationMeters,
                                         float4 centerMaterial, float4 centerExtended, float4 centerTransient,
                                         float localSlopeMagnitude, float edgeFade, bool isFineLevel,
                                         MesoExtendedOperatorUniforms uniforms) {
    float4 smoothDomeField = centerTransient;
    float baselineMeters = centerElevationMeters;
    if (!isFineLevel) {
        const float wideEast =
            sampleGridTexelNearest(referenceCoarseElevationTexture, centerTexel + int2(10, 0), gridDimension).x;
        const float wideWest =
            sampleGridTexelNearest(referenceCoarseElevationTexture, centerTexel + int2(-10, 0), gridDimension).x;
        const float wideSouth =
            sampleGridTexelNearest(referenceCoarseElevationTexture, centerTexel + int2(0, 10), gridDimension).x;
        const float wideNorth =
            sampleGridTexelNearest(referenceCoarseElevationTexture, centerTexel + int2(0, -10), gridDimension).x;
        const float baselineElevation =
            sampleGridTexelNearest(referenceCoarseElevationTexture, centerTexel, gridDimension).x;
        const float2 wideGradient =
            float2(wideEast - wideWest, wideSouth - wideNorth) / max(20.0 * cellSpacingMeters, 1.0);
        const float wideConvexity =
            (baselineElevation - 0.25 * (wideEast + wideWest + wideSouth + wideNorth)) / max(10.0 * cellSpacingMeters, 1.0);
        smoothDomeField = float4(baselineElevation, wideGradient.x, wideGradient.y, wideConvexity);
        baselineMeters = baselineElevation;
    } else {
        const float2 normalizedCoordinates = float2(pixelCoordinate) / max(float(gridDimension - 1u), 1.0);
        smoothDomeField =
            sampleGridBilinear(sourceTransientFlowTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
        // Strictly use exact 2048x2048 baseline fine elevation (NEVER 512x512 bilinear smoothDomeField.x!) so steep
        // cleaved monolith cliff faces stay 100% razor-smooth with ZERO coarse-grid bilinear diagonal teeth!
        baselineMeters = sampleGridTexelNearest(referenceFineElevationTexture, centerTexel, gridDimension).x;
    }

    // Evaluate exfoliation & cryoplanation targets strictly from exact baseline elevation so shells & cliffs stay smooth.
    float exfoliationTargetMeters = 0.0;
    float exfoliationSpallMeters = 0.0;
    float cryogenicTargetMeters = 0.0;
    float cryogenicMaskMeters = 0.0;
    evaluateExfoliationSheetingTargetOffset(domainHorizontalMeters, baselineMeters, centerMaterial.x, smoothDomeField,
                                            uniforms, exfoliationTargetMeters, exfoliationSpallMeters);
    evaluateCryogenicTerraceAndLobeTargetOffset(domainHorizontalMeters, baselineMeters, centerMaterial.x,
                                                smoothDomeField, uniforms, cryogenicTargetMeters, cryogenicMaskMeters);

    const float operatorWeight = uniforms.cellSpacingDomainWeightAndFlags.z;
    const float targetElevationMeters =
        baselineMeters + (exfoliationTargetMeters + cryogenicTargetMeters) * operatorWeight * edgeFade;
    const float relaxationRate = isFineLevel ? 0.34 : 0.26;
    const float appliedDeltaMeters = clamp((targetElevationMeters - centerElevationMeters) * relaxationRate, -18.0, 18.0);
    destinationElevationTexture.Store(pixelCoordinate, max(centerElevationMeters + appliedDeltaMeters, 16.0));
    destinationSurfaceMaterialTexture.Store(
        pixelCoordinate, float4(centerMaterial.x, centerMaterial.y, centerMaterial.z,
                                min(centerMaterial.w + max(-appliedDeltaMeters, 0.0) * 0.24, 128.0)));
    destinationExtendedStateTexture.Store(
        pixelCoordinate,
        float4(centerExtended.x, centerExtended.y, centerExtended.z,
               max(centerExtended.w, (exfoliationSpallMeters + cryogenicMaskMeters) * operatorWeight * edgeFade)));
    destinationTransientFlowTexture.Store(pixelCoordinate, smoothDomeField);
}
