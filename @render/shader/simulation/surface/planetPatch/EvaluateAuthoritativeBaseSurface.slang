#pragma once

#include "simulation/surface/planetPatch/AuthoritativeBaseSurfaceSample.slang"
#include "simulation/surface/planetPatch/SamplePlanetDelaunayPatch.slang"
#include "simulation/surface/planetPatch/SphereAnchoredCrustRelief.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/PlanetSurfaceMaterialCommon.slang"

// Single authoritative route-independent base surface evaluator shared by SurfaceInitializeDomains.comp
// and SurfaceContinuumShift.comp (#113): evaluates sphere-intrinsic Delaunay state, phase equilibrium,
// differentiated solid lithology, and sphere-anchored volcanic crust relief at true physical coordinates.
AuthoritativeBaseSurfaceSample evaluateAuthoritativeBaseSurfaceSampleCommon(
    StructuredBuffer<PlanetDelaunayTriangle> planetPatchTriangles,
    uint patchTriangleCount,
    float localEastMeters,
    float localNorthMeters,
    float planetRadiusMeters,
    StructuredBuffer<GpuMaterialParameters> materialTable,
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
    equilibratedMaterialIndex = resolvePlanetSurfaceMaterialIndex(
        patchSample.selectedMaterialIndex, thermodynamicMaterialIndex, equilibratedMaterialIndex,
        isRheologicallyLocked, materialTable
    );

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
