#pragma once

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Resolved per-crater freshness, relief, burial exposure, and deterministic seeds shared across aftermath stages.
struct CraterAftermathState {
    std::uint64_t craterAftermathSeed = 0U;
    std::uint64_t secondaryAftermathSeed = 0U;
    std::uint64_t tertiaryAftermathSeed = 0U;
    double effectiveExcavationMeters = 0.0;
    double effectiveRimMeters = 0.0;
    double effectiveUpliftMeters = 0.0;
    double burialFillMeters = 0.0;
    double totalReliefMeters = 0.0;
    double degradationFraction = 0.0;
    double freshnessFraction = 0.0;
    double complexityBlendFraction = 0.0;
    double peakRingBlendFraction = 0.0;
    double burialExposureFraction = 0.0;
    double topCapFadeFraction = 0.0;
    double reliefExposureFraction = 0.0;
    double opticalFreshnessFraction = 0.0;
    bool active = false;
};

} // namespace derivean::simulation::crustalImpacts
