#pragma once

#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

// Reusable scratch buffers avoiding per-iteration heap allocations inside Stage A and Stage B continuum loops.
struct ConservativeHillslopeScratch {
    std::vector<float> faceFluxEastCubicMeters;
    std::vector<float> faceFluxSouthCubicMeters;
    std::vector<float> nextElevationMeters;
    std::vector<float> nextTalusThicknessMeters;
    std::vector<float> nextExhumationDepthMeters;
    std::vector<float> nextFluidThicknessMeters;
};

struct ConservativeHillslopeParameters {
    std::uint32_t sideCells = 0U;
    float baseDiffusivityStepSquareMeters = 0.0f;
    float talusReferenceThicknessMeters = 4.0f;
    float intactSlopeHeadroom = 0.62f;
    float jointAnisotropyStrength = 0.0f;
    // When true, sets exterior boundary fluxes identically to zero (closed-domain mass conservation verification).
    bool zeroExteriorBoundaryFlux = false;
};

// Strictly finite-volume mass-conserving nonlinear dry hillslope & rockfall step (Roering, Kirchner & Dietrich 1999;
// Carson & Kirkby 1972; Pollard & Aydin 1988). Every interior face flux cancels identically between neighbor cells,
// moving slumped rock from steep cliff crests (increasing exhumationDepthMeters) into lower scree cones
// (increasing talusThicknessMeters). Produces bitwise-identical results across thread counts.
void stepConservativeRoeringDryHillslope(
    const ConservativeHillslopeParameters& parameters, std::span<const float> cellSpacingMetersU,
    std::span<const float> cellSpacingMetersV, std::span<const float> cellAreaSquareMeters,
    std::span<const float> rockDamage, std::span<const float> localRockCompetence,
    std::span<const float> principalAxisU, std::span<const float> principalAxisV,
    std::span<const float> principalAnisotropy, std::vector<float>& elevationMetersInOut,
    std::vector<float>& talusThicknessMetersInOut, std::vector<float>& exhumationDepthMetersInOut,
    ConservativeHillslopeScratch& scratch, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::regionalCrustCascade
