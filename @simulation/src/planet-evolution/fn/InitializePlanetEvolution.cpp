#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"
#include "column-atmosphere/fn/MagmaOceanVolatileEquilibrium.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>

namespace derivean::simulation::planetEvolution {

std::expected<planetColumns::PlanetColumns, std::string> initializePlanetColumns(
    const planetColumns::PlanetParameters& parameters, std::stop_token cancellation) {
    if (auto valid = planetColumns::validatePlanetParameters(parameters); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Planet initialization cancelled");
    }

    const double coreMassKilograms = parameters.totalMassKilograms * parameters.ironMassFraction;
    const double nonCoreMassKilograms = parameters.totalMassKilograms - coreMassKilograms;
    const auto volatileBudget = columnAtmosphere::computeInitialVolatileInventoryBudget(
        nonCoreMassKilograms, parameters.enableAtmosphere, parameters.volatileInventoryScale);

    auto allocated = planetColumns::allocateInitialPlanetColumns(
        parameters, volatileBudget.totalVolatileMassKilograms(), cancellation);
    if (!allocated) {
        return std::unexpected(std::move(allocated.error()));
    }

    planetColumns::PlanetColumns columns = std::move(allocated->columns);
    if (parameters.enableAtmosphere) {
        const std::uint32_t count = columns.columnCount();
        const double surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared;
        const double totalSurfaceAreaSquareMeters = allocated->totalSurfaceAreaSquareMeters;
        const double meanSurfaceTemperature = allocated->meanSurfaceTemperatureKelvin;
        const double meanMantleTemperature = allocated->meanMantleTemperatureKelvin;
        const double meanLiquidFraction = allocated->meanSurfaceLiquidFraction;
        double initialSilicateVaporMass = 0.0;
        columns.atmosphere = columnAtmosphere::initializePlanetAtmosphereState(
            volatileBudget, allocated->totalMantleMassKilograms, allocated->totalBasaltMassKilograms,
            surfaceGravityMetersPerSecondSquared, totalSurfaceAreaSquareMeters, meanSurfaceTemperature,
            meanMantleTemperature, meanLiquidFraction, initialSilicateVaporMass);
        // Draw initial equilibrium silicate vapor conservatively out of primordial basalt crust so bulk silicate mass
        // equals silicateMassKilograms to machine precision at t = 0.
        const double totalBasaltMass = allocated->totalBasaltMassKilograms;
        if (initialSilicateVaporMass > 0.0 && totalBasaltMass > 0.0) {
            const double removedFraction = std::clamp(initialSilicateVaporMass / totalBasaltMass, 0.0, 0.50);
            world::CompensatedSum actualRemovedSum{};
            for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
                const double beforeBasalt = columns.basaltMassKilograms[columnIndex];
                const double retentionFraction = std::clamp(1.0 - removedFraction, 0.0, 1.0);
                const std::uint8_t activeCount = columns.stratigraphy.activeUnitCount[columnIndex];
                for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                    columns.stratigraphy.layers[unitIndex]
                        .maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex] *= retentionFraction;
                }
                planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, columnIndex);
                const double removed = std::max(0.0, beforeBasalt - columns.basaltMassKilograms[columnIndex]);
                const double actualAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    columns.basaltMassKilograms[columnIndex] / actualAreaSquareMeters;
                columns.crustInternalEnergyJoules[columnIndex] =
                    columns.basaltMassKilograms[columnIndex] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(columns.crustTemperatureKelvin[columnIndex]);
                world::accumulate(actualRemovedSum, removed);
            }
            columns.atmosphere.atmosphericSilicateVaporMassKilograms = world::combined(actualRemovedSum);
            columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
                columnAtmosphere::computeVolatileReservoirTargetEnergyJoules(columns.atmosphere, meanSurfaceTemperature,
                                                                             meanMantleTemperature);
            columnAtmosphere::refreshDerivedAtmosphereState(columns.atmosphere, surfaceGravityMetersPerSecondSquared,
                                                            totalSurfaceAreaSquareMeters, meanSurfaceTemperature);
        }
        if (columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms > 0.0) {
            columnAtmosphere::synchronizeSpatialCrustCarbonatePartition(
                columns, columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms, 0.0, 0.0);
            for (std::uint32_t columnIndex = 0U; columnIndex < count; ++columnIndex) {
                const double actualAreaSquareMeters = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
                columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                    planetColumns::computeColumnFlexuralCrustMassPerAreaKilogramsPerSquareMeter(
                        columns, columnIndex, 1.0 / actualAreaSquareMeters);
            }
        }
    }

    columnImpacts::initializeColumnImpactCatalog(columns);
    planetColumns::computeColumnIsostasy(columns);
    if (auto valid = planetColumns::validatePlanetColumnsState(columns); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    return columns;
}

} // namespace derivean::simulation::planetEvolution
