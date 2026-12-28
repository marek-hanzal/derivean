#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiSpanAirIntervalHelpers.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::engine::stratifiedDaytimeCoupling {

CoupledSurfaceFlowTarget makeCoupledSurfaceFlowTargetFromPatch(
    surfaceFlowPatch::LocalSurfaceFlowPatch& patch, std::uint32_t carrierFluidPropertyRowIndex,
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>*
        cellDissolvedSoluteMassKilogramsPerSquareMeter) noexcept {
    CoupledSurfaceFlowTarget target{};
    const double halfExtentMeters = 0.5 * static_cast<double>(patch.gridSideCells) * patch.cellSpacingMeters;
    target.graph = patch.sharedGraph.get();
    target.state = &patch.state;
    target.localPatch = &patch;
    target.cellDissolvedSoluteMassKilogramsPerSquareMeter = cellDissolvedSoluteMassKilogramsPerSquareMeter;
    target.cellCountEast = patch.gridSideCells;
    target.cellCountRow = patch.gridSideCells;
    target.cellSpacingMeters = patch.cellSpacingMeters;
    target.originEastMeters = -halfExtentMeters;
    target.originNorthMeters = halfExtentMeters;
    target.rowIncreasesNorth = false;
    target.carrierFluidPropertyRowIndex = carrierFluidPropertyRowIndex;
    target.solverConfiguration = patch.solverConfiguration;
    return target;
}

std::optional<std::size_t> mapStratifiedColumnToSurfaceFlowCellIndex(
    const stratifiedContinuum::StratifiedMatterVolume& volume, std::uint32_t eastIndex, std::uint32_t northIndex,
    const CoupledSurfaceFlowTarget& target) noexcept {
    if (!target.isValid() || eastIndex >= volume.columnCountEast || northIndex >= volume.columnCountNorth) {
        return std::nullopt;
    }
    if (target.explicitColumnToSurfaceFlowCellIndex != nullptr &&
        !target.explicitColumnToSurfaceFlowCellIndex->empty()) {
        const std::size_t columnIndex =
            static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(volume.columnCountEast) +
            static_cast<std::size_t>(eastIndex);
        if (columnIndex >= target.explicitColumnToSurfaceFlowCellIndex->size()) {
            return std::nullopt;
        }
        const std::uint32_t mappedFlowCellIndex = (*target.explicitColumnToSurfaceFlowCellIndex)[columnIndex];
        if (mappedFlowCellIndex == invalidCoupledSurfaceFlowCellIndex ||
            mappedFlowCellIndex >= target.state->cells.size()) {
            return std::nullopt;
        }
        return static_cast<std::size_t>(mappedFlowCellIndex);
    }
    const double columnEastMeters =
        volume.originEastMeters + (static_cast<double>(eastIndex) + 0.5) * volume.columnSpacingMeters;
    const double columnNorthMeters =
        volume.originNorthMeters + (static_cast<double>(northIndex) + 0.5) * volume.columnSpacingMeters;
    const double relativeEast = (columnEastMeters - target.originEastMeters) / target.cellSpacingMeters;
    const double relativeRow = target.rowIncreasesNorth
                                   ? ((columnNorthMeters - target.originNorthMeters) / target.cellSpacingMeters)
                                   : ((target.originNorthMeters - columnNorthMeters) / target.cellSpacingMeters);
    if (!std::isfinite(relativeEast) || !std::isfinite(relativeRow) || relativeEast < 0.0 || relativeRow < 0.0) {
        return std::nullopt;
    }
    const auto flowEastIndex = static_cast<std::int64_t>(std::floor(relativeEast));
    const auto flowRowIndex = static_cast<std::int64_t>(std::floor(relativeRow));
    if (flowEastIndex < 0 || flowRowIndex < 0 || flowEastIndex >= static_cast<std::int64_t>(target.cellCountEast) ||
        flowRowIndex >= static_cast<std::int64_t>(target.cellCountRow)) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(flowRowIndex) * static_cast<std::size_t>(target.cellCountEast) +
           static_cast<std::size_t>(flowEastIndex);
}

double computeStratifiedColumnTopElevationMeters(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                                 std::size_t columnIndex) noexcept {
    if (columnIndex + 1U >= volume.columnSpanOffsets.size()) {
        return volume.basalElevationMeters;
    }
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    if (beginOffset >= endOffset || endOffset > volume.spans.size()) {
        return volume.basalElevationMeters;
    }
    return volume.spans[endOffset - 1U].topElevationMeters;
}

double resolveColumnActiveSurfaceFlowBedElevationMeters(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                                        std::size_t columnIndex,
                                                        double referenceBedElevationMeters) noexcept {
    if (columnIndex + 1U >= volume.columnSpanOffsets.size()) {
        return volume.basalElevationMeters;
    }
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const std::span<const stratifiedContinuum::StratifiedColumnSpan> columnSpans(
        volume.spans.data() + beginOffset,
        (endOffset >= beginOffset && endOffset <= volume.spans.size()) ? (endOffset - beginOffset) : 0U);
    return detail::resolveColumnClosestAirInterval(columnSpans, volume.basalElevationMeters,
                                                   referenceBedElevationMeters)
        .floorElevationMeters;
}

double computeSurfaceFlowCellMobileFluidMassKilograms(const CoupledSurfaceFlowTarget& target,
                                                      std::size_t cellIndex) noexcept {
    const auto& cell = target.state->cells[cellIndex];
    const double cellArea = std::max(target.graph->cellAreasSquareMeters[cellIndex], 0.0);
    const double fluidDensity = std::max(cell.densityKilogramsPerCubicMeter, 1.0);
    return std::max(cell.mobileDepthMeters, 0.0) * cellArea * fluidDensity;
}

void depositConservedFluidAndSolutesIntoSurfaceFlowCell(
    CoupledSurfaceFlowTarget& target, std::size_t cellIndex, double addedFluidMassKilograms,
    double incomingFluidDensityKilogramsPerCubicMeter, double incomingTemperatureKelvin,
    const std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>&
        addedSoluteMassKilograms) noexcept {
    if (!target.isValid() || cellIndex >= target.state->cells.size()) {
        return;
    }
    auto& cell = target.state->cells[cellIndex];
    const double cellArea = std::max(target.graph->cellAreasSquareMeters[cellIndex], 1.0e-12);
    const double boundedIncomingDensity = std::max(incomingFluidDensityKilogramsPerCubicMeter, 1.0);
    if (addedFluidMassKilograms > 0.0) {
        const double previousVolume = std::max(cell.mobileDepthMeters, 0.0) * cellArea;
        const double previousDensity = std::max(cell.densityKilogramsPerCubicMeter, 1.0);
        const double previousMass = previousVolume * previousDensity;
        const double addedVolume = addedFluidMassKilograms / boundedIncomingDensity;
        const double updatedVolume = previousVolume + addedVolume;
        const double updatedMass = previousMass + addedFluidMassKilograms;
        if (updatedVolume > 0.0 && updatedMass > 0.0) {
            cell.mobileDepthMeters = updatedVolume / cellArea;
            cell.densityKilogramsPerCubicMeter = updatedMass / updatedVolume;
            const double boundedIncomingTemperature =
                std::max(incomingTemperatureKelvin, stratifiedContinuum::minimumTemperatureKelvin);
            cell.temperatureKelvin =
                previousMass > 0.0
                    ? ((previousMass * cell.temperatureKelvin + addedFluidMassKilograms * boundedIncomingTemperature) /
                       updatedMass)
                    : boundedIncomingTemperature;
            const double meltingWidth = cell.liquidusTemperatureKelvin - cell.solidusTemperatureKelvin;
            cell.liquidMassFraction =
                meltingWidth > 1.0e-6
                    ? std::clamp((cell.temperatureKelvin - cell.solidusTemperatureKelvin) / meltingWidth, 0.0, 1.0)
                    : ((cell.temperatureKelvin >= cell.solidusTemperatureKelvin) ? 1.0 : 0.0);
        }
        if (target.perCellDepositedFluidMassKilograms != nullptr &&
            cellIndex < target.perCellDepositedFluidMassKilograms->size()) {
            (*target.perCellDepositedFluidMassKilograms)[cellIndex] += addedFluidMassKilograms;
        }
        if (target.localPatch != nullptr) {
            if (cellIndex < target.localPatch->cellSkinTemperaturesKelvin.size()) {
                target.localPatch->cellSkinTemperaturesKelvin[cellIndex] = cell.temperatureKelvin;
            }
            if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) {
                target.localPatch->hasActiveMobileFlow = true;
            }
        }
    }

    if (target.cellDissolvedSoluteMassKilogramsPerSquareMeter != nullptr) {
        auto& cellSolutes = (*target.cellDissolvedSoluteMassKilogramsPerSquareMeter)[cellIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            cellSolutes[speciesIndex] += std::max(0.0, addedSoluteMassKilograms[speciesIndex]) / cellArea;
        }
    }
}

void withdrawConservedFluidAndSolutesFromSurfaceFlowCell(
    CoupledSurfaceFlowTarget& target, std::size_t cellIndex, double requestedFluidMassKilograms,
    double& withdrawnFluidMassKilogramsOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>&
        withdrawnSoluteMassKilogramsOut) noexcept {
    withdrawnFluidMassKilogramsOut = 0.0;
    withdrawnSoluteMassKilogramsOut.fill(0.0);
    if (!target.isValid() || cellIndex >= target.state->cells.size() || !(requestedFluidMassKilograms > 0.0)) {
        return;
    }
    auto& cell = target.state->cells[cellIndex];
    const double cellArea = std::max(target.graph->cellAreasSquareMeters[cellIndex], 1.0e-12);
    const double cellDensity = std::max(cell.densityKilogramsPerCubicMeter, 1.0);
    const double availableFluidMass = std::max(cell.mobileDepthMeters, 0.0) * cellArea * cellDensity;
    if (!(availableFluidMass > 0.0)) {
        return;
    }
    const double actualWithdrawnMass = std::min(requestedFluidMassKilograms, availableFluidMass);
    const double withdrawalFraction = std::clamp(actualWithdrawnMass / availableFluidMass, 0.0, 1.0);
    cell.mobileDepthMeters = std::max(0.0, availableFluidMass - actualWithdrawnMass) / (cellArea * cellDensity);
    withdrawnFluidMassKilogramsOut = actualWithdrawnMass;
    if (target.perCellWithdrawnFluidMassKilograms != nullptr &&
        cellIndex < target.perCellWithdrawnFluidMassKilograms->size()) {
        (*target.perCellWithdrawnFluidMassKilograms)[cellIndex] += actualWithdrawnMass;
    }
    if (target.cellDissolvedSoluteMassKilogramsPerSquareMeter != nullptr) {
        auto& cellSolutes = (*target.cellDissolvedSoluteMassKilogramsPerSquareMeter)[cellIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
             ++speciesIndex) {
            const double cellSoluteMassKilograms = std::max(0.0, cellSolutes[speciesIndex]) * cellArea;
            const double withdrawnSoluteKilograms = cellSoluteMassKilograms * withdrawalFraction;
            cellSolutes[speciesIndex] = std::max(0.0, cellSoluteMassKilograms - withdrawnSoluteKilograms) / cellArea;
            withdrawnSoluteMassKilogramsOut[speciesIndex] = withdrawnSoluteKilograms;
        }
    }
}

void synchronizeSurfaceFlowBedElevations(const stratifiedContinuum::StratifiedMatterVolume& volume,
                                         CoupledSurfaceFlowTarget* surfaceFlowTarget) {
    if (surfaceFlowTarget == nullptr || !surfaceFlowTarget->isValid()) {
        return;
    }
    const std::size_t flowCellCount = surfaceFlowTarget->state->cells.size();
    std::vector<world::CompensatedSum> elevationSums(flowCellCount);
    std::vector<std::uint32_t> overlapCounts(flowCellCount, 0U);
    for (std::uint32_t northIndex = 0U; northIndex < volume.columnCountNorth; ++northIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < volume.columnCountEast; ++eastIndex) {
            const auto mappedCellIndex =
                mapStratifiedColumnToSurfaceFlowCellIndex(volume, eastIndex, northIndex, *surfaceFlowTarget);
            if (!mappedCellIndex) {
                continue;
            }
            const std::size_t columnIndex =
                static_cast<std::size_t>(northIndex) * static_cast<std::size_t>(volume.columnCountEast) +
                static_cast<std::size_t>(eastIndex);
            const double referenceBedMeters = surfaceFlowTarget->state->cells[*mappedCellIndex].bedElevationMeters;
            world::accumulate(elevationSums[*mappedCellIndex], resolveColumnActiveSurfaceFlowBedElevationMeters(
                                                                   volume, columnIndex, referenceBedMeters));
            ++overlapCounts[*mappedCellIndex];
        }
    }
    std::uint32_t wetCellCount = 0U;
    for (std::size_t flowCellIndex = 0U; flowCellIndex < flowCellCount; ++flowCellIndex) {
        if (overlapCounts[flowCellIndex] > 0U) {
            surfaceFlowTarget->state->cells[flowCellIndex].bedElevationMeters =
                world::combined(elevationSums[flowCellIndex]) / static_cast<double>(overlapCounts[flowCellIndex]);
        }
        if (surfaceFlowTarget->state->cells[flowCellIndex].mobileDepthMeters >
            simulation::surfaceFlow::defaultWettingThresholdMeters) {
            ++wetCellCount;
        }
    }
    if (surfaceFlowTarget->localPatch != nullptr) {
        surfaceFlowTarget->localPatch->wetCellCount = wetCellCount;
        surfaceFlowTarget->localPatch->hasActiveMobileFlow = (wetCellCount > 0U);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
