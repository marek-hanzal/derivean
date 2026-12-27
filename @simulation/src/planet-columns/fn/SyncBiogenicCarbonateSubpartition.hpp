#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::planetColumns {

// Canonical stoichiometric CaCO3 / CO2 mass ratio (100.0869 / 44.0095 ~= 2.27421) and calcite bulk rock density
// (Morse & Mackenzie 1990; docs/credits.md) shared with CrustalLithologyTransferHelpers.hpp without circular coupling.
inline constexpr double calciumCarbonateMolarMassKilogramsPerMole = 0.1000869;
inline constexpr double stoichiometricCarbonateMassPerCarbonDioxideMass =
    calciumCarbonateMolarMassKilogramsPerMole / atmosphereState::carbonDioxideMolarMassKilogramsPerMole;
inline constexpr double carbonateRockDensityKilogramsPerCubicMeter = 2'710.0;

// Strictly clamps biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] into
// [0.0, crustCarbonateCarbonDioxideMassKilograms[columnIndex]] so biogenic carbonate remains a pure sub-partition
// with zero carbon double-counting.
inline void clampBiogenicCarbonateToCrustCarbonate(PlanetColumns& columns, std::size_t columnIndex) noexcept {
    if (columnIndex >= columns.biogenicCarbonateCarbonDioxideMassKilograms.size()) {
        return;
    }
    const double crustCarbonateLimit =
        columnIndex < columns.crustCarbonateCarbonDioxideMassKilograms.size()
            ? std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex])
            : 0.0;
    const double currentBiogenic = columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex];
    columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
        std::isfinite(currentBiogenic) ? std::clamp(currentBiogenic, 0.0, crustCarbonateLimit) : 0.0;
}

// Scales biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] down proportionally whenever
// crustCarbonateCarbonDioxideMassKilograms[columnIndex] decreases (erosion, subduction, thermal decarbonation, or
// impact excavation), preserving the biogenic mass fraction while enforcing 0 <= biogenic <= crustCarbonate.
inline void scaleBiogenicCarbonateProportionally(PlanetColumns& columns, std::size_t columnIndex,
                                                 double previousCrustCarbonateKilograms) noexcept {
    if (columnIndex >= columns.biogenicCarbonateCarbonDioxideMassKilograms.size() ||
        columnIndex >= columns.crustCarbonateCarbonDioxideMassKilograms.size()) {
        return;
    }
    const double updatedCrustCarbonate = std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
    const double rawBiogenic = columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex];
    double biogenic = (std::isfinite(rawBiogenic) && rawBiogenic > 0.0) ? rawBiogenic : 0.0;
    if (!(updatedCrustCarbonate > 0.0)) {
        biogenic = 0.0;
    } else if (previousCrustCarbonateKilograms > 0.0 && updatedCrustCarbonate < previousCrustCarbonateKilograms) {
        const double retentionFraction = std::clamp(updatedCrustCarbonate / previousCrustCarbonateKilograms, 0.0, 1.0);
        biogenic = std::min(updatedCrustCarbonate, biogenic * retentionFraction);
    } else {
        biogenic = std::min(updatedCrustCarbonate, biogenic);
    }
    columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] = biogenic;
}

// Converts stored biogenic carbonate CO2 sub-partition mass [kg CO2] into equivalent solid CaCO3 reef/limestone
// thickness [m] on a column of known surface area [m^2].
[[nodiscard]] inline double computeColumnBiogenicCarbonateThicknessMeters(const PlanetColumns& columns,
                                                                          std::size_t columnIndex,
                                                                          double cellAreaSquareMeters) noexcept {
    if (columnIndex >= columns.biogenicCarbonateCarbonDioxideMassKilograms.size() || !(cellAreaSquareMeters > 0.0)) {
        return 0.0;
    }
    const double biogenicCarbonDioxideMass = columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex];
    if (!std::isfinite(biogenicCarbonDioxideMass) || !(biogenicCarbonDioxideMass > 0.0)) {
        return 0.0;
    }
    return (biogenicCarbonDioxideMass * stoichiometricCarbonateMassPerCarbonDioxideMass) /
           (cellAreaSquareMeters * carbonateRockDensityKilogramsPerCubicMeter);
}

// Canonical 4-component flexural crustal mass per unit area [kg/m^2]: basalt + felsic + surface iron + stoichiometric
// CaCO3 rock mass (Morse & Mackenzie 1990), shared identically across flexure, initialization, and crustal tectonics.
[[nodiscard]] inline double computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(
    const PlanetColumns& columns, std::size_t columnIndex, double inverseCellAreaPerSquareMeter) noexcept {
    const double carbonateRockMassKilograms =
        columnIndex < columns.crustCarbonateCarbonDioxideMassKilograms.size()
            ? (std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) *
               stoichiometricCarbonateMassPerCarbonDioxideMass)
            : 0.0;
    return (columns.basaltMassKilograms[columnIndex] + columns.felsicMassKilograms[columnIndex] +
            columns.surfaceIronMassKilograms[columnIndex] + carbonateRockMassKilograms) *
           inverseCellAreaPerSquareMeter;
}

} // namespace derivean::simulation::planetColumns
