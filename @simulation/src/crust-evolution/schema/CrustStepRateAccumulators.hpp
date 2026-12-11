#pragma once

#include <cstdint>
#include <span>

namespace derivean::simulation::crustEvolution {

// Step-accumulated cell and edge mass/enthalpy transfers divided once by stepDeltaSeconds for step-averaged rates.
struct CrustStepRateAccumulators {
    std::span<double> cellHotspotAddedKilograms;
    std::span<double> cellArcAddedKilograms;
    std::span<double> cellOrogenicContinentalDeltaKilograms;
    std::span<double> cellSlabCoolingJoules;
    std::span<double> edgeSubductedBasaltKilograms;
    std::span<double> edgeArcFelsicKilograms;
    std::span<std::int8_t> edgeFluxSubductingSide;
    std::span<std::uint8_t> edgeFluxPolarityMixed;
};

} // namespace derivean::simulation::crustEvolution
