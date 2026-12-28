#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum {

StratifiedVolumeMassInventory computeStratifiedVolumeMassInventory(const StratifiedMatterVolume& volume) noexcept {
    StratifiedVolumeMassInventory inventory{};
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    world::CompensatedSum solidSum{};
    world::CompensatedSum fluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> soluteSums{};

    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (columnIndex + 1U >= volume.columnSpanOffsets.size()) {
            break;
        }
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset =
            std::min<std::size_t>(volume.columnSpanOffsets[columnIndex + 1U], volume.spans.size());
        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            const StratifiedColumnSpan& span = volume.spans[spanIndex];
            world::accumulate(solidSum, span.solidMassKilogramsPerSquareMeter * cellAreaSquareMeters);
            world::accumulate(fluidSum, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * cellAreaSquareMeters);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(soluteSums[speciesIndex],
                                  span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] *
                                      cellAreaSquareMeters);
            }
            if (spanIndex > beginOffset &&
                span.bottomElevationMeters >
                    volume.spans[spanIndex - 1U].topElevationMeters + verticalContactToleranceMeters) {
                ++inventory.totalAirGapCount;
            }
            ++inventory.totalSpanCount;
        }
    }

    inventory.totalSolidMassKilograms = world::combined(solidSum);
    inventory.totalCarrierFluidMassKilograms = world::combined(fluidSum);
    world::CompensatedSum totalSystemSum{};
    world::accumulate(totalSystemSum, inventory.totalSolidMassKilograms);
    world::accumulate(totalSystemSum, inventory.totalCarrierFluidMassKilograms);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        inventory.totalDissolvedSoluteMassKilograms[speciesIndex] = world::combined(soluteSums[speciesIndex]);
        world::accumulate(totalSystemSum, inventory.totalDissolvedSoluteMassKilograms[speciesIndex]);
    }
    inventory.totalSystemMassKilograms = world::combined(totalSystemSum);
    return inventory;
}

void accumulateBoundaryFluxes(StratifiedVolumeBoundaryFluxes& cumulative,
                              const StratifiedVolumeBoundaryFluxes& stepFluxes) noexcept {
    cumulative.rechargeInflowCarrierFluidMassKilograms += stepFluxes.rechargeInflowCarrierFluidMassKilograms;
    cumulative.seepageOutflowCarrierFluidMassKilograms += stepFluxes.seepageOutflowCarrierFluidMassKilograms;
    cumulative.evaporatedCarrierFluidMassKilograms += stepFluxes.evaporatedCarrierFluidMassKilograms;
    cumulative.weatheredExportSolidMassKilograms += stepFluxes.weatheredExportSolidMassKilograms;
    cumulative.weatheredExportCarrierFluidMassKilograms += stepFluxes.weatheredExportCarrierFluidMassKilograms;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        cumulative.rechargeInflowSoluteMassKilograms[speciesIndex] +=
            stepFluxes.rechargeInflowSoluteMassKilograms[speciesIndex];
        cumulative.seepageOutflowSoluteMassKilograms[speciesIndex] +=
            stepFluxes.seepageOutflowSoluteMassKilograms[speciesIndex];
        cumulative.weatheredExportSoluteMassKilograms[speciesIndex] +=
            stepFluxes.weatheredExportSoluteMassKilograms[speciesIndex];
    }
}

bool verifyStratifiedStepMassConservation(const StratifiedVolumeMassInventory& inventoryBefore,
                                          const StratifiedVolumeMassInventory& inventoryAfter,
                                          const StratifiedVolumeBoundaryFluxes& stepBoundaryFluxes,
                                          double relativeTolerance, double& relativeErrorOut,
                                          double& absoluteResidualKilogramsOut) noexcept {
    world::CompensatedSum expectedDelta{};
    world::accumulate(expectedDelta, stepBoundaryFluxes.rechargeInflowCarrierFluidMassKilograms);
    world::accumulate(expectedDelta, -stepBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms);
    world::accumulate(expectedDelta, -stepBoundaryFluxes.evaporatedCarrierFluidMassKilograms);
    world::accumulate(expectedDelta, -stepBoundaryFluxes.weatheredExportSolidMassKilograms);
    world::accumulate(expectedDelta, -stepBoundaryFluxes.weatheredExportCarrierFluidMassKilograms);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        world::accumulate(expectedDelta, stepBoundaryFluxes.rechargeInflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedDelta, -stepBoundaryFluxes.seepageOutflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedDelta, -stepBoundaryFluxes.weatheredExportSoluteMassKilograms[speciesIndex]);
    }
    const double actualDelta = inventoryAfter.totalSystemMassKilograms - inventoryBefore.totalSystemMassKilograms;
    const double residualKilograms = actualDelta - world::combined(expectedDelta);
    const double referenceScaleKilograms =
        std::max({std::abs(inventoryBefore.totalSystemMassKilograms), std::abs(inventoryAfter.totalSystemMassKilograms),
                  defaultConservationAbsoluteFloorKilograms});
    const double relativeError = std::abs(residualKilograms) / referenceScaleKilograms;
    absoluteResidualKilogramsOut = residualKilograms;
    relativeErrorOut = relativeError;

    const bool allFinite = std::isfinite(inventoryBefore.totalSystemMassKilograms) &&
                           std::isfinite(inventoryAfter.totalSystemMassKilograms) && std::isfinite(residualKilograms) &&
                           std::isfinite(relativeError) &&
                           inventoryAfter.totalSolidMassKilograms >= -defaultConservationAbsoluteFloorKilograms &&
                           inventoryAfter.totalCarrierFluidMassKilograms >= -defaultConservationAbsoluteFloorKilograms;
    return allFinite && relativeError <= std::max(relativeTolerance, 0.0);
}

} // namespace derivean::engine::stratifiedContinuum
