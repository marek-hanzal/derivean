#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnStratigraphy::detail {

// Evaluates dimensionless Steefel & Lasaga (1994) saturation-ratio activity sum_k w_k * min(x_k / x_eq,k, 1) uniformly
// from aqueousPoreSoluteTable without hardcoded material branches.
[[nodiscard]] inline double computeReactiveSoluteSaturationActivity(const StratigraphicHorizonUnit& unit) noexcept {
    const double fluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
    const std::array<double, aqueousPoreSoluteSpeciesCount> masses{
        std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter),
        std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter),
    };
    const double totalSolution = fluid + masses[0U] + masses[1U] + masses[2U];
    if (!(fluid > 0.0) || !(totalSolution > 0.0)) {
        return 0.0;
    }
    double weightedSaturation = 0.0;
    for (std::size_t speciesIndex = 0U; speciesIndex < aqueousPoreSoluteSpeciesCount; ++speciesIndex) {
        const auto& row = aqueousPoreSoluteTable[speciesIndex];
        const double solutionFraction = masses[speciesIndex] / totalSolution;
        const double saturationRatio =
            row.equilibriumSolutionMassFractionAt298Kelvin > 0.0
                ? std::min(solutionFraction / row.equilibriumSolutionMassFractionAt298Kelvin, 1.0)
                : 0.0;
        weightedSaturation += row.cementationReactivityWeight * saturationRatio;
    }
    return std::clamp(weightedSaturation, 0.0, 1.0);
}

struct HorizonCementationPrecipitationDelta {
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double silicaMassPerAreaKilogramsPerSquareMeter = 0.0;
    double evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    bool precipitatedAnySolid = false;
};

// Conservatively precipitates depleted aqueous pore-fluid solutes into their corresponding solid horizon constituents
// so that delta(solute mass) + delta(solid mass) == 0 per species.
[[nodiscard]] inline HorizonCementationPrecipitationDelta precipitateReactivePoreSolutesDuringCementation(
    StratigraphicHorizonUnit& unit, double cementationAdvance, double remainingUncemented) noexcept {
    HorizonCementationPrecipitationDelta delta{};
    if (!(cementationAdvance > 0.0) || !(remainingUncemented > 1.0e-6)) {
        return delta;
    }
    const double soluteRetention =
        std::exp(-cementationSoluteDepletionFraction * (cementationAdvance / remainingUncemented));
    const double precipitationFraction = std::clamp(1.0 - soluteRetention, 0.0, 1.0);
    if (!(precipitationFraction > 0.0)) {
        return delta;
    }
    const double precipitatedCarbonate =
        std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) * precipitationFraction;
    if (precipitatedCarbonate > 0.0) {
        unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter - precipitatedCarbonate);
        const double precipitatedCarbonDioxide =
            precipitatedCarbonate / stoichiometricCarbonateMassPerCarbonDioxideMass;
        unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter += precipitatedCarbonDioxide;
        delta.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = precipitatedCarbonDioxide;
        delta.precipitatedAnySolid = true;
    }
    const double precipitatedSilica =
        std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) * precipitationFraction;
    if (precipitatedSilica > 0.0) {
        unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter - precipitatedSilica);
        unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter += precipitatedSilica;
        delta.silicaMassPerAreaKilogramsPerSquareMeter = precipitatedSilica;
        delta.precipitatedAnySolid = true;
    }
    const double precipitatedHalite =
        std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) * precipitationFraction;
    if (precipitatedHalite > 0.0) {
        unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
            std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter - precipitatedHalite);
        unit.evaporiteMassPerAreaKilogramsPerSquareMeter += precipitatedHalite;
        delta.evaporiteMassPerAreaKilogramsPerSquareMeter = precipitatedHalite;
        delta.precipitatedAnySolid = true;
    }
    return delta;
}

} // namespace derivean::simulation::columnStratigraphy::detail
