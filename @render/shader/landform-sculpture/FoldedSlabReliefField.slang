// Unified pure-geometry 10x10 km multi-regime relief sculpture field dispatcher (strictly physical-geometric
// mechanisms — zero named geological entities or per-material branches).
// Regime 0: Dendritic branching crest massif with open trough & concave debris aprons.
// Regime 1: Diffusive broad upland massif with walkable rounded shoulders & carved amphitheater headwalls.
// Regime 2: Stepped tilted tabular blocks with differential strata escarpments & incised structural trenches.
// Regime 3: Collapsed summit caldera & concave-up stratocone with radial barrancos, flank vents, and viscous flow lobes.
#pragma once

#include "landform-sculpture/CalderaConeMassifField.slang"
#include "landform-sculpture/DendriticCrestMassifField.slang"
#include "landform-sculpture/DiffusiveUplandMassifField.slang"
#include "landform-sculpture/FoldedSlabBeddingFacets.slang"
#include "landform-sculpture/SteppedBlockEscarpmentField.slang"

static const float foldedSlabDomainHalfExtentMeters = 5000.0;
static const uint reliefRegimeDendriticCrestMassif = 0u;
static const uint reliefRegimeDiffusiveUplandMassif = 1u;
static const uint reliefRegimeSteppedBlockEscarpments = 2u;
static const uint reliefRegimeCalderaConeMassif = 3u;

struct FoldedSlabMacroSample {
    float elevationMeters;
    float rockExposure;
    float structuralSharpness;
    float couloirIncisionMask;
    float dipTangent;
};

struct FoldedSlabSurfaceSample {
    float3 worldPositionMeters;
    float elevationMeters;
    float rockExposure;
    float structuralSharpness;
    float couloirIncisionMask;
    float strataPhase;
    float dipTangent;
};

FoldedSlabMacroSample evaluateMacroReliefSurface(float2 domainHorizontalMeters, uint reliefRegimeIndex) {
    float elevationMeters = 48.0;
    float rockExposure = 0.0;
    float structuralSharpness = 0.0;
    float incisionMask = 0.0;
    float dipTangent = 0.65;

    if (reliefRegimeIndex == reliefRegimeDiffusiveUplandMassif) {
        evaluateDiffusiveUplandMassif(domainHorizontalMeters, elevationMeters, rockExposure, structuralSharpness,
                                      incisionMask, dipTangent);
    } else if (reliefRegimeIndex == reliefRegimeSteppedBlockEscarpments) {
        evaluateSteppedBlockEscarpments(domainHorizontalMeters, elevationMeters, rockExposure, structuralSharpness,
                                        incisionMask, dipTangent);
    } else if (reliefRegimeIndex == reliefRegimeCalderaConeMassif) {
        evaluateCalderaConeMassif(domainHorizontalMeters, elevationMeters, rockExposure, structuralSharpness,
                                  incisionMask, dipTangent);
    } else {
        evaluateDendriticCrestMassif(domainHorizontalMeters, elevationMeters, rockExposure, structuralSharpness,
                                     incisionMask, dipTangent);
    }

    FoldedSlabMacroSample result;
    result.elevationMeters = max(elevationMeters, 8.0);
    result.rockExposure = saturate(rockExposure);
    result.structuralSharpness = saturate(structuralSharpness);
    result.couloirIncisionMask = saturate(incisionMask);
    result.dipTangent = dipTangent;
    return result;
}

FoldedSlabMacroSample evaluateFoldedSlabMacroSurface(float2 domainHorizontalMeters) {
    return evaluateMacroReliefSurface(domainHorizontalMeters, reliefRegimeDendriticCrestMassif);
}

FoldedSlabSurfaceSample evaluateMacroReliefSurfaceWithDetail(float2 domainHorizontalMeters, uint reliefRegimeIndex,
                                                             float filterWidthMeters) {
    const FoldedSlabMacroSample macroSample = evaluateMacroReliefSurface(domainHorizontalMeters, reliefRegimeIndex);
    float strataPhase = 0.0;
    const float detailElevationMeters = evaluateCleanStructuralBeddingMeters(
        domainHorizontalMeters, macroSample.elevationMeters, macroSample.rockExposure, macroSample.dipTangent,
        reliefRegimeIndex, filterWidthMeters, strataPhase);
    const float finalElevationMeters = max(macroSample.elevationMeters + detailElevationMeters, 8.0);

    FoldedSlabSurfaceSample surfaceSample;
    surfaceSample.worldPositionMeters = float3(domainHorizontalMeters.x, finalElevationMeters, domainHorizontalMeters.y);
    surfaceSample.elevationMeters = finalElevationMeters;
    surfaceSample.rockExposure = macroSample.rockExposure;
    surfaceSample.structuralSharpness = macroSample.structuralSharpness;
    surfaceSample.couloirIncisionMask = macroSample.couloirIncisionMask;
    surfaceSample.strataPhase = strataPhase;
    surfaceSample.dipTangent = macroSample.dipTangent;
    return surfaceSample;
}
