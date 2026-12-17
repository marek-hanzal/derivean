#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Reusable scratch buffers avoiding per-iteration heap allocations inside Stage A, Stage B, and Stage C loops.
struct ConservativeHillslopeScratch {
    std::vector<float> faceFluxEastCubicMeters;
    std::vector<float> faceFluxSouthCubicMeters;
    std::vector<float> spallMeters;
    std::vector<float> nextElevationMeters;
    std::vector<float> nextIntactElevationMeters;
    std::vector<float> nextGranularThicknessMeters;
    std::vector<float> nextExhumationDepthMeters;
    std::vector<float> nextFluidThicknessMeters;
    std::vector<float> nextFluidTemperatureKelvin;
};

struct ConservativeHillslopeParameters {
    std::uint32_t sideCells = 0U;
    float baseDiffusivityStepSquareMeters = 0.0f;
    float granularReferenceThicknessMeters = 4.0f;
    float intactSlopeHeadroom = 0.62f;
    float jointAnisotropyStrength = 0.0f;
    float gravityMetersPerSecondSquared = 9.81f;
    float rockDensityKilogramsPerCubicMeter = static_cast<float>(referenceIntactRockDensityKilogramsPerCubicMeter);
    float referenceLaboratoryCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    // Optional cap on contiguous steep-scarp walk cells for grid-independent Culmann cliff height (0 = auto ~36 m
    // span).
    std::uint32_t maximumCulmannScarpWalkCells = 0U;
    // When true, sets exterior boundary fluxes identically to zero (closed-domain mass conservation verification).
    bool zeroExteriorBoundaryFlux = false;
};

// Strictly finite-volume mass-conserving two-layer dry rockfall & granular hillslope step:
// 1. Cohesive intactElevationMeters (Culmann 1866; Hoek & Brown 1997; Schmidt & Montgomery 1995): NEVER diffused by
//    Roering hillslope transport. Holds steep 60-88 deg bedrock cliff faces up to critical height H_c(beta); ONLY
//    unstable excess above H_c(beta) spalls conservatively in-place from intactElevationMeters ->
//    granularThicknessMeters.
// 2. Cohesionless granularThicknessMeters (Carson & Kirkby 1972; Roering, Kirchner & Dietrich 1999): THE ONLY LAYER
//    transported across interior faces at repose slope S_c = tan(34 deg), strictly flux-limited by donor granular
//    depth.
// Synchronous Jacobi stencil; bitwise identical across thread counts; total solid volume conserved.
void stepConservativeRoeringDryHillslope(
    const ConservativeHillslopeParameters& parameters, std::span<const float> cellSpacingMetersU,
    std::span<const float> cellSpacingMetersV, std::span<const float> cellAreaSquareMeters,
    std::span<const float> rockDamage, std::span<const float> localRockCompetence,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::vector<float>& intactElevationMetersInOut,
    std::vector<float>& granularThicknessMetersInOut, std::vector<float>& elevationMetersInOut,
    std::vector<float>& exhumationDepthMetersInOut, ConservativeHillslopeScratch& scratch,
    core::WorkQueue* workQueue = nullptr, std::span<const float> cellCohesionPascals = {},
    std::span<const float> impactBrecciaDamage = {});

} // namespace derivean::engine::regionalCrustCascade
