#pragma once

#include "crust-evolution/schema/CrustCellState.hpp"
#include "crust-evolution/schema/CrustEdgeState.hpp"
#include "crust-evolution/schema/CrustMassLedger.hpp"

#include <optional>
#include <vector>

namespace derivean::simulation::crustEvolution {

struct CrustPlanetState {
    std::vector<CrustCellState> cells;
    std::vector<CrustEdgeState> edges;
    CrustMassLedger massLedger{};

    double continentalAreaFraction = 0.0;
    double meanCrustThicknessMeters = 0.0;
    double meanOceanicCrustThicknessMeters = 0.0;
    double meanContinentalCrustThicknessMeters = 0.0;
    double maximumCrustThicknessMeters = 0.0;
    double meanOceanicCrustAgeYears = 0.0;
    double maximumOceanicCrustAgeYears = 0.0;
    double meanContinentalCrustAgeYears = 0.0;

    double totalOceanicRidgeLengthMeters = 0.0;
    double totalContinentalRiftLengthMeters = 0.0;
    double totalSubductionLengthMeters = 0.0;
    double totalCollisionLengthMeters = 0.0;
    double meanSlabPullForcePerMeterNewtons = 0.0;
    std::optional<double> continentalCrustOnsetAgeYears = std::nullopt;
};

} // namespace derivean::simulation::crustEvolution
