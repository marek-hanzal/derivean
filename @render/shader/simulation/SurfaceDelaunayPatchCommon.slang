#pragma once
// Cohesive shared GPU local spherical Delaunay patch sampling, sphere-anchored volcanic crust relief,
// route-independent base surface evaluation (#113), differentiated lithology resolution, and Dekker (1971)
// 48-bit product helpers shared by SurfaceInitializeDomains.comp and SurfaceContinuumShift.comp (382 lines).

#include "simulation/PhaseEquilibriumCommon.slang"

struct PlanetDelaunayTriangle {
    float4 dualBasis0AndBedrock0;
    float4 dualBasis1AndBedrock1;
    float4 dualBasis2AndBedrock2;
    float4 fluidDepth012;
    float4 depthEnthalpyHigh012;
    float4 depthEnthalpyLow012;
    float4 chemicalCrust012AndBasaltSlot;
    float4 felsicFraction012AndGraniteSlot;
    float4 firstVertexColumnMomentumInAnchor;
    float4 secondVertexColumnMomentumInAnchor;
    float4 thirdVertexColumnMomentumInAnchor;
};

struct SurfaceDelaunaySample {
    float bedrockElevationMeters;
    float thermalColumnDepthMeters;
    float baseTheta;
    float residualTheta;
    float chemicalCrustMeters;
    float felsicFraction;
    float basaltSlot;
    float graniteSlot;
    bool differentiationActive;
    uint matchedTriangleIndex;
    float3 barycentricWeights;
    float3 queryDirectionInAnchor;
};

struct AuthoritativeBaseSurfaceSample {
    float bedrockElevationMeters;
    float thermalColumnDepthMeters;
    float baseTheta;
    float residualTheta;
    float clampedSpecificEnthalpy;
    float temperatureKelvin;
    float solidFraction;
    uint materialIndex;
    bool isRheologicallyLocked;
    bool wasClamped;
    uint matchedTriangleIndex;
    SurfaceDelaunaySample delaunaySample;
};

// Fast-math-safe 48-bit product (high, low) = factorA * factorB + residualTerm using exact 12-bit mantissa
// splitting (Dekker 1971, including the Veltkamp split, #86).
void computeDoubleSingleProductPlusResidual(
    float factorA,
    float factorB,
    float residualTerm,
    out float highOut,
    out float lowOut
) {
    const float factorAHigh = asfloat(asuint(factorA) & 0xFFFFF000u);
    const float factorALow = factorA - factorAHigh;
    const float factorBHigh = asfloat(asuint(factorB) & 0xFFFFF000u);
    const float factorBLow = factorB - factorBHigh;
    highOut = factorAHigh * factorBHigh;
    lowOut = 0.0;
    addDoubleSingleFastMathSafe(highOut, lowOut, factorAHigh * factorBLow + factorALow * factorBHigh);
    addDoubleSingleFastMathSafe(highOut, lowOut, factorALow * factorBLow);
    addDoubleSingleFastMathSafe(highOut, lowOut, residualTerm);
}

// Evaluates the exact sphere-anchored volcanic crust relief [m] matching BuildSurfaceCrustReliefParams.cpp (#108).
float evaluateGlobalCrustReliefCommon(
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    float4 waveVectorAndPhase[8],
    float4 amplitudes03,
    float4 amplitudes47
) {
    const float radius = max(planetRadiusMeters, 1.0);
    const float distanceMeters = sqrt(localEastMeters * localEastMeters + localNorthMeters * localNorthMeters);
    const float angularDistanceRadians = distanceMeters / radius;
    const float sincValue = computeAccurateSincGpu(angularDistanceRadians);
    const float halfAngleRadians = 0.5 * angularDistanceRadians;
    const float halfSine = halfAngleRadians * computeAccurateSincGpu(halfAngleRadians);
    const float deltaEastMeters = localEastMeters * sincValue;
    const float deltaNorthMeters = localNorthMeters * sincValue;
    const float deltaUpMeters = -2.0 * radius * halfSine * halfSine;

    float reliefMeters = 0.0;
    [unroll]
    for (uint modeIndex = 0u; modeIndex < 4u; ++modeIndex) {
        const float amplitude = amplitudes03[modeIndex];
        if (amplitude > 0.0) {
            const float4 waveVector = waveVectorAndPhase[modeIndex];
            reliefMeters += amplitude * sin(
                waveVector.w + waveVector.x * deltaEastMeters + waveVector.y * deltaNorthMeters + waveVector.z * deltaUpMeters
            );
        }
    }
    [unroll]
    for (uint modeIndex = 0u; modeIndex < 4u; ++modeIndex) {
        const float amplitude = amplitudes47[modeIndex];
        if (amplitude > 0.0) {
            const float4 waveVector = waveVectorAndPhase[modeIndex + 4u];
            reliefMeters += amplitude * sin(
                waveVector.w + waveVector.x * deltaEastMeters + waveVector.y * deltaNorthMeters + waveVector.z * deltaUpMeters
            );
        }
    }
    return reliefMeters;
}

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
        normalizedWeight0 * matched.chemicalCrust012AndBasaltSlot.x +
        normalizedWeight1 * matched.chemicalCrust012AndBasaltSlot.y +
        normalizedWeight2 * matched.chemicalCrust012AndBasaltSlot.z;
    result.felsicFraction =
        normalizedWeight0 * matched.felsicFraction012AndGraniteSlot.x +
        normalizedWeight1 * matched.felsicFraction012AndGraniteSlot.y +
        normalizedWeight2 * matched.felsicFraction012AndGraniteSlot.z;
    result.basaltSlot = matched.chemicalCrust012AndBasaltSlot.w;
    result.graniteSlot = matched.felsicFraction012AndGraniteSlot.w;
    result.differentiationActive = (result.basaltSlot >= 0.0);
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

uint resolveDifferentiatedSolidSlotCommon(
    uint equilibratedMaterialIndex,
    bool isRheologicallyLocked,
    SurfaceDelaunaySample sample
) {
    if (isRheologicallyLocked && sample.differentiationActive) {
        if (sample.chemicalCrustMeters >= 2000.0 && sample.felsicFraction >= 0.70 && sample.graniteSlot >= 0.0) {
            return uint(sample.graniteSlot + 0.5);
        }
        if (sample.chemicalCrustMeters >= 400.0 && sample.felsicFraction >= 0.30) {
            return uint(sample.basaltSlot + 0.5);
        }
    }
    return equilibratedMaterialIndex;
}

// Single authoritative route-independent base surface evaluator shared by SurfaceInitializeDomains.comp
// and SurfaceContinuumShift.comp (#113): evaluates sphere-intrinsic Delaunay state, phase equilibrium,
// differentiated solid lithology, and sphere-anchored volcanic crust relief at true physical coordinates.
AuthoritativeBaseSurfaceSample evaluateAuthoritativeBaseSurfaceSampleCommon(
    StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles,
    uint patchTriangleCount,
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    GpuMaterialParameters thermodynamicMaterial,
    uint thermodynamicMaterialIndex,
    float effectiveFloorEnthalpy,
    float maximumEnthalpy,
    bool differentiationEnabled,
    float4 crustReliefWaveVectorAndPhase[8],
    float4 crustReliefAmplitudes03,
    float4 crustReliefAmplitudes47,
    uint hintTriangleIndex
) {
    const SurfaceDelaunaySample patchSample = samplePlanetDelaunayPatchHintedCommon(
        planetPatchTriangles,
        patchTriangleCount,
        localEastMeters,
        localNorthMeters,
        planetRadiusMeters,
        hintTriangleIndex
    );
    const float rawSpecificEnthalpy = patchSample.baseTheta + patchSample.residualTheta;
    const float clampedSpecificEnthalpy = clamp(rawSpecificEnthalpy, effectiveFloorEnthalpy, maximumEnthalpy);
    const bool wasClamped =
        (rawSpecificEnthalpy < effectiveFloorEnthalpy) || (rawSpecificEnthalpy > maximumEnthalpy);

    float equilibratedTemperature = 0.0;
    float equilibratedSolidFraction = 0.0;
    uint equilibratedMaterialIndex = thermodynamicMaterialIndex;
    bool isRheologicallyLocked = false;
    equilibratePhaseFromEnthalpy(
        clampedSpecificEnthalpy,
        thermodynamicMaterial,
        thermodynamicMaterialIndex,
        equilibratedTemperature,
        equilibratedSolidFraction,
        equilibratedMaterialIndex,
        isRheologicallyLocked
    );
    if (differentiationEnabled) {
        equilibratedMaterialIndex = resolveDifferentiatedSolidSlotCommon(
            equilibratedMaterialIndex,
            isRheologicallyLocked,
            patchSample
        );
    }

    const float localWaveMobileScale = computeMobileLiquidFraction(equilibratedSolidFraction);
    const float crustMaturityScale =
        (differentiationEnabled && patchSample.differentiationActive)
            ? clamp(patchSample.chemicalCrustMeters / 200.0, 0.0, 1.0)
            : 0.0;
    const float solidCrustReliefScale = (1.0 - localWaveMobileScale) * crustMaturityScale;
    float resolvedBedrockMeters = patchSample.bedrockElevationMeters;
    if (solidCrustReliefScale > 0.0) {
        resolvedBedrockMeters += solidCrustReliefScale * evaluateGlobalCrustReliefCommon(
            localEastMeters,
            localNorthMeters,
            planetRadiusMeters,
            crustReliefWaveVectorAndPhase,
            crustReliefAmplitudes03,
            crustReliefAmplitudes47
        );
    }

    AuthoritativeBaseSurfaceSample outputSample;
    outputSample.bedrockElevationMeters = resolvedBedrockMeters;
    outputSample.thermalColumnDepthMeters = patchSample.thermalColumnDepthMeters;
    outputSample.baseTheta = patchSample.baseTheta;
    outputSample.residualTheta = patchSample.residualTheta;
    outputSample.clampedSpecificEnthalpy = clampedSpecificEnthalpy;
    outputSample.temperatureKelvin = equilibratedTemperature;
    outputSample.solidFraction = equilibratedSolidFraction;
    outputSample.materialIndex = equilibratedMaterialIndex;
    outputSample.isRheologicallyLocked = isRheologicallyLocked;
    outputSample.wasClamped = wasClamped;
    outputSample.matchedTriangleIndex = patchSample.matchedTriangleIndex;
    outputSample.delaunaySample = patchSample;
    return outputSample;
}

float2 computeAuthoritativeBaseSurfaceColumnMomentum(
    StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles,
    AuthoritativeBaseSurfaceSample baseSurface,
    float localDepthMeters
) {
    if (baseSurface.isRheologicallyLocked || localDepthMeters <= 0.0) {
        return float2(0.0, 0.0);
    }
    const PlanetDelaunayTriangle triangle = planetPatchTriangles[baseSurface.matchedTriangleIndex];
    const float3 weights = baseSurface.delaunaySample.barycentricWeights;
    const float planetDepthMeters = dot(weights, triangle.fluidDepth012.xyz);
    if (planetDepthMeters <= 0.0) {
        return float2(0.0, 0.0);
    }
    const float3 planetColumnMomentumInAnchor =
        weights.x * triangle.firstVertexColumnMomentumInAnchor.xyz +
        weights.y * triangle.secondVertexColumnMomentumInAnchor.xyz +
        weights.z * triangle.thirdVertexColumnMomentumInAnchor.xyz;
    const float3 queryDirection = baseSurface.delaunaySample.queryDirectionInAnchor;
    const float3 tangentMomentum = planetColumnMomentumInAnchor -
        dot(planetColumnMomentumInAnchor, queryDirection) * queryDirection;
    // Convert tangent momentum to velocity with the planet inspector's 1 µm guard, then scale it for local depth.
    return tangentMomentum.xy * (localDepthMeters / max(planetDepthMeters, 1.0e-6));
}
