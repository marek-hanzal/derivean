#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/fn/EvaluateCrustThermalProperties.hpp"
#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cstddef>
#include <span>

namespace derivean::simulation::crustEvolution {

// At initial magma-ocean lockup, extract a chilled primordial basaltic quench lid conservatively from upper mantle
// (nominal 7 km chilled basalt skin, scaled down if ambient mantle is cooler than modern ridge melting).
[[nodiscard]] inline bool extractPrimordialQuenchCrust(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    CrustPlanetState& workingState, MantleCrustThermalCoupling* workingCoupling, double& availableMantleMassKilograms,
    double& stepBasaltAddedKilograms) noexcept {
    const std::size_t cellCount = grid.totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double primordialThicknessMeters = std::min(
            modernMidOceanRidgeCrustThicknessMeters,
            computeRidgeDecompressionCrustThicknessMeters(thermalCells[cellIndex].mantlePotentialTemperatureKelvin));
        const double areaSquareMeters = grid.cellAreasSquareMeters[cellIndex];
        const double inverseAreaPerSquareMeter = grid.cellInverseAreasPerSquareMeter[cellIndex];
        const double requestedMassKilograms =
            oceanicBasaltDensityKilogramsPerCubicMeter * primordialThicknessMeters * areaSquareMeters;
        const double localUpperLimitKilograms =
            workingCoupling != nullptr
                ? std::max(0.0, 0.5 * workingCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex] *
                                    areaSquareMeters)
                : availableMantleMassKilograms;
        const double extractedMassKilograms =
            std::min({std::max(0.0, availableMantleMassKilograms), localUpperLimitKilograms,
                      std::max(0.0, requestedMassKilograms)});
        const double extractedColumnMassKilogramsPerSquareMeter = extractedMassKilograms * inverseAreaPerSquareMeter;
        auto& cell = workingState.cells[cellIndex];
        cell.oceanicBasaltMassPerSquareMeter += extractedColumnMassKilogramsPerSquareMeter;
        cell.lithosphereAgeSeconds = 0.0;
        cell.plateThermalAgeSeconds = 0.0;
        if (workingCoupling != nullptr && extractedColumnMassKilogramsPerSquareMeter > 0.0) {
            const double oldUpperMass = workingCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex];
            if (oldUpperMass <= 0.0) {
                return false;
            }
            const double enthalpyColumn =
                extractedColumnMassKilogramsPerSquareMeter *
                (workingCoupling->upperMantleEnthalpiesJoulesPerSquareMeter[cellIndex] / oldUpperMass);
            const double radiogenicColumn =
                extractedColumnMassKilogramsPerSquareMeter *
                (workingCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] / oldUpperMass);
            workingCoupling->upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex] -=
                extractedColumnMassKilogramsPerSquareMeter;
            workingCoupling->upperMantleEnthalpiesJoulesPerSquareMeter[cellIndex] -= enthalpyColumn;
            workingCoupling->upperMantleRadiogenicMassesPerSquareMeter[cellIndex] -= radiogenicColumn;
            cell.crustColumnEnthalpyJoulesPerSquareMeter += enthalpyColumn;
            cell.oceanicBasaltRadiogenicMassPerSquareMeter += radiogenicColumn;
            refreshCrustTemperatureAndRadiogenicFlux(cell,
                                                     workingCoupling->instantaneousRadiogenicPowerWattsPerKilogram);
        }
        refreshDerivedCrustCellProperties(cell);
        stepBasaltAddedKilograms += extractedMassKilograms;
        availableMantleMassKilograms -= extractedMassKilograms;
    }
    return true;
}

} // namespace derivean::simulation::crustEvolution
