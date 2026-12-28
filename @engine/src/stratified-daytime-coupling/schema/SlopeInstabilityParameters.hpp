#pragma once

#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Controls for Iverson (2000, DOI 10.1029/2000WR900090) pore-pressure and leaching-modulated
// Mohr-Coulomb slope instability and deterministic downslope debris routing.
struct SlopeInstabilityParameters {
    bool enableSlopeInstability = true;
    double beddingCohesionCouplingFactor = defaultBeddingCohesionCouplingFactor;
    // Positive value overrides the data-driven granular internal friction angle; <= 0 derives tan(phi)
    // uniformly from SolidMatrixPropertyRow and brittleDamageFraction.
    double internalFrictionAngleOverrideRadians = 0.0;
    double minimumSlipDipTangent = minimumSlopeDipTangent;
    std::uint32_t maximumRunoutSteps = defaultMaximumLandslideRunoutSteps;
    bool synchronizeCoupledSurfaceFlowBeds = true;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
