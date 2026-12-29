#include "stratified-continuum/fn/VerifyStratifiedConservation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum {

StratifiedVolumeMassInventory computeStratifiedVolumeMassInventory(
    const StratifiedMatterVolume& volume, std::array<double, maximumCarrierFluidRows>* carrierFluidMassByRowOut,
    bool* hasInvalidCarrierFluidRowOut) noexcept {
    StratifiedVolumeMassInventory inventory{};
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    world::CompensatedSum solidSum{};
    world::CompensatedSum fluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> soluteSums{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> fluidRowSums{};
    bool hasInvalidFluidRow = false;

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
            const double fluidMass = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
            if (span.carrierFluidPropertyRowIndex >= maximumCarrierFluidRows) {
                hasInvalidFluidRow = true;
            } else if (fluidMass != 0.0) {
                const double cellFluidMass = fluidMass * cellAreaSquareMeters;
                world::accumulate(fluidSum, cellFluidMass);
                if (carrierFluidMassByRowOut != nullptr) {
                    world::accumulate(fluidRowSums[span.carrierFluidPropertyRowIndex], cellFluidMass);
                }
            }
            if (span.carrierFluidPropertyRowIndex >= maximumCarrierFluidRows && fluidMass != 0.0) {
                world::accumulate(fluidSum, fluidMass * cellAreaSquareMeters);
            }
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                const double soluteMass = span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
                if (soluteMass != 0.0) {
                    world::accumulate(soluteSums[speciesIndex], soluteMass * cellAreaSquareMeters);
                }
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
    if (carrierFluidMassByRowOut != nullptr) {
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            (*carrierFluidMassByRowOut)[rowIndex] = world::combined(fluidRowSums[rowIndex]);
        }
    }
    if (hasInvalidCarrierFluidRowOut != nullptr) {
        *hasInvalidCarrierFluidRowOut = hasInvalidFluidRow;
    }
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

void accumulateInternalPhaseTransfers(StratifiedInternalPhaseTransfers& cumulative,
                                      const StratifiedInternalPhaseTransfers& stepTransfers) noexcept {
    cumulative.solidifiedCarrierFluidMassKilograms += stepTransfers.solidifiedCarrierFluidMassKilograms;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        cumulative.solidifiedSoluteMassKilograms[speciesIndex] +=
            stepTransfers.solidifiedSoluteMassKilograms[speciesIndex];
        cumulative.dissolvedSolidToSoluteMassKilograms[speciesIndex] +=
            stepTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex];
        cumulative.precipitatedSoluteToSolidMassKilograms[speciesIndex] +=
            stepTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex];
    }
}

bool verifyStratifiedStepMassConservation(const StratifiedVolumeMassInventory& inventoryBefore,
                                          const StratifiedVolumeMassInventory& inventoryAfter,
                                          const StratifiedVolumeBoundaryFluxes& stepBoundaryFluxes,
                                          const StratifiedInternalPhaseTransfers& internalPhaseTransfers,
                                          double relativeTolerance, double& maximumRelativeErrorOut,
                                          double& absoluteTotalResidualKilogramsOut) noexcept {
    const double boundedTolerance = std::max(relativeTolerance, 0.0);
    bool allPoolsConserved = true;
    double worstRelativeError = 0.0;

    const auto checkPool = [&](double massBefore, double massAfter, double expectedDelta,
                               double* residualOut) noexcept {
        const double residual = (massAfter - massBefore) - expectedDelta;
        const double referenceScale = std::max({std::abs(massBefore), std::abs(massAfter), std::abs(expectedDelta),
                                                defaultConservationAbsoluteFloorKilograms});
        const double relativeError = std::abs(residual) / referenceScale;
        if (residualOut != nullptr) {
            *residualOut = residual;
        }
        const bool poolValid = std::isfinite(massBefore) && std::isfinite(massAfter) && std::isfinite(expectedDelta) &&
                               std::isfinite(residual) && std::isfinite(relativeError) &&
                               massAfter >= -defaultConservationAbsoluteFloorKilograms &&
                               relativeError <= boundedTolerance;
        worstRelativeError = std::max(worstRelativeError, std::isfinite(relativeError) ? relativeError : 1.0);
        allPoolsConserved = allPoolsConserved && poolValid;
    };

    // 1. Solid matrix constituent balance.
    world::CompensatedSum expectedSolidDelta{};
    world::accumulate(expectedSolidDelta, -stepBoundaryFluxes.weatheredExportSolidMassKilograms);
    world::accumulate(expectedSolidDelta, internalPhaseTransfers.solidifiedCarrierFluidMassKilograms);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        world::accumulate(expectedSolidDelta, internalPhaseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSolidDelta,
                          internalPhaseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);
        world::accumulate(expectedSolidDelta,
                          -internalPhaseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
    }
    checkPool(inventoryBefore.totalSolidMassKilograms, inventoryAfter.totalSolidMassKilograms,
              world::combined(expectedSolidDelta), nullptr);

    // 2. Carrier pore fluid constituent balance.
    world::CompensatedSum expectedFluidDelta{};
    world::accumulate(expectedFluidDelta, stepBoundaryFluxes.rechargeInflowCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.evaporatedCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -stepBoundaryFluxes.weatheredExportCarrierFluidMassKilograms);
    world::accumulate(expectedFluidDelta, -internalPhaseTransfers.solidifiedCarrierFluidMassKilograms);
    checkPool(inventoryBefore.totalCarrierFluidMassKilograms, inventoryAfter.totalCarrierFluidMassKilograms,
              world::combined(expectedFluidDelta), nullptr);

    // 3. Individual dissolved solute species balances.
    world::CompensatedSum expectedTotalDelta{};
    world::accumulate(expectedTotalDelta, stepBoundaryFluxes.rechargeInflowCarrierFluidMassKilograms);
    world::accumulate(expectedTotalDelta, -stepBoundaryFluxes.seepageOutflowCarrierFluidMassKilograms);
    world::accumulate(expectedTotalDelta, -stepBoundaryFluxes.evaporatedCarrierFluidMassKilograms);
    world::accumulate(expectedTotalDelta, -stepBoundaryFluxes.weatheredExportSolidMassKilograms);
    world::accumulate(expectedTotalDelta, -stepBoundaryFluxes.weatheredExportCarrierFluidMassKilograms);

    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        world::CompensatedSum expectedSpeciesDelta{};
        world::accumulate(expectedSpeciesDelta, stepBoundaryFluxes.rechargeInflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.seepageOutflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -stepBoundaryFluxes.weatheredExportSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta, -internalPhaseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          internalPhaseTransfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedSpeciesDelta,
                          -internalPhaseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);
        checkPool(inventoryBefore.totalDissolvedSoluteMassKilograms[speciesIndex],
                  inventoryAfter.totalDissolvedSoluteMassKilograms[speciesIndex], world::combined(expectedSpeciesDelta),
                  nullptr);

        world::accumulate(expectedTotalDelta, stepBoundaryFluxes.rechargeInflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedTotalDelta, -stepBoundaryFluxes.seepageOutflowSoluteMassKilograms[speciesIndex]);
        world::accumulate(expectedTotalDelta, -stepBoundaryFluxes.weatheredExportSoluteMassKilograms[speciesIndex]);
    }

    // 4. Total coupled system mass balance.
    checkPool(inventoryBefore.totalSystemMassKilograms, inventoryAfter.totalSystemMassKilograms,
              world::combined(expectedTotalDelta), &absoluteTotalResidualKilogramsOut);

    maximumRelativeErrorOut = worstRelativeError;
    return allPoolsConserved;
}

bool verifyStratifiedStepMassConservation(const StratifiedVolumeMassInventory& inventoryBefore,
                                          const StratifiedVolumeMassInventory& inventoryAfter,
                                          const StratifiedVolumeBoundaryFluxes& stepBoundaryFluxes,
                                          double relativeTolerance, double& maximumRelativeErrorOut,
                                          double& absoluteTotalResidualKilogramsOut) noexcept {
    return verifyStratifiedStepMassConservation(inventoryBefore, inventoryAfter, stepBoundaryFluxes,
                                                StratifiedInternalPhaseTransfers{}, relativeTolerance,
                                                maximumRelativeErrorOut, absoluteTotalResidualKilogramsOut);
}

} // namespace derivean::engine::stratifiedContinuum
