#include "stratified-daytime-coupling/fn/PorousSurfaceFlowCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalOutcropSpringSeepage.hpp"
#include "stratified-daytime-coupling/fn/InternalSurfaceInfiltrationStage.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cstddef>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void advancePorousSurfaceFlowCoupling(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                      CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                      const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds,
                                      core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                      CoupledDaytimePhaseTransfers& internalPhaseTransfersInOut,
                                      PorousSurfaceCouplingDiagnostics& diagnosticsInOut) {
    if (volume.spans.empty() || !(stepDeltaSeconds > 0.0)) {
        return;
    }
    detail::applyAtmosphericRainfallInfiltration(volume, catalog, surfaceFlowTarget, parameters, stepDeltaSeconds,
                                                 workQueue, boundaryFluxesInOut, diagnosticsInOut);
    detail::applySurfaceFlowInfiltrationAndBankImbibition(volume, catalog, surfaceFlowTarget, parameters,
                                                          stepDeltaSeconds, workQueue, boundaryFluxesInOut,
                                                          diagnosticsInOut);
    if (!parameters.enablePerchedSpringSeepage) {
        return;
    }

    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const bool hasValidFlow = surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid();
    auto& daytimeWorkspace = detail::acquireDaytimeCouplingWorkspace();
    daytimeWorkspace.springPackets.resetForColumns(columnCount);
    const std::size_t chunkCount = daytimeWorkspace.springPackets.activeChunkCount;
    daytimeWorkspace.chunkPhaseTransfers.assign(chunkCount, CoupledDaytimePhaseTransfers{});
    daytimeWorkspace.chunkPrecipitatedSolid.assign(chunkCount, 0.0);
    daytimeWorkspace.chunkSolidifiedFluid.assign(chunkCount, 0.0);

    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicChunkColumns);
        auto& chunkPackets = daytimeWorkspace.springPackets.chunkEvents[chunkIndex];
        CoupledDaytimePhaseTransfers chunkPhaseTransfers{};
        double chunkPrecipitated = 0.0;
        double chunkSolidified = 0.0;
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            detail::evaluateColumnOutcropSpringDischarges(columnIndex, volume, catalog, surfaceFlowTarget, parameters,
                                                          stepDeltaSeconds, chunkPackets, chunkPhaseTransfers,
                                                          chunkPrecipitated, chunkSolidified);
        }
        daytimeWorkspace.chunkPhaseTransfers[chunkIndex] = chunkPhaseTransfers;
        daytimeWorkspace.chunkPrecipitatedSolid[chunkIndex] = chunkPrecipitated;
        daytimeWorkspace.chunkSolidifiedFluid[chunkIndex] = chunkSolidified;
    });

    world::CompensatedSum springFluidSum{};
    world::CompensatedSum externalFluidSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> externalFluidByRowSums{};
    world::CompensatedSum precipitatedSum{};
    world::CompensatedSum solidifiedSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> solidifiedByRowSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> externalSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> precipitatedSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> solidifiedSoluteSums{};

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(precipitatedSum, daytimeWorkspace.chunkPrecipitatedSolid[chunkIndex]);
        world::accumulate(solidifiedSum, daytimeWorkspace.chunkSolidifiedFluid[chunkIndex]);
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            world::accumulate(
                solidifiedByRowSums[rowIndex],
                daytimeWorkspace.chunkPhaseTransfers[chunkIndex].solidifiedCarrierFluidMassByRowKilograms[rowIndex]);
        }
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(precipitatedSoluteSums[speciesIndex],
                              daytimeWorkspace.chunkPhaseTransfers[chunkIndex]
                                  .baseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);
            world::accumulate(solidifiedSoluteSums[speciesIndex],
                              daytimeWorkspace.chunkPhaseTransfers[chunkIndex]
                                  .baseTransfers.solidifiedSoluteMassKilograms[speciesIndex]);
        }
        for (const auto& packet : daytimeWorkspace.springPackets.chunkEvents[chunkIndex]) {
            world::accumulate(springFluidSum, packet.fluidMassKilograms);
            if (packet.routesToSurfaceFlowCell && hasValidFlow) {
                depositConservedFluidAndSolutesIntoSurfaceFlowCell(
                    *surfaceFlowTarget, packet.targetFlowCellIndex, packet.fluidMassKilograms,
                    packet.fluidDensityKilogramsPerCubicMeter, packet.fluidTemperatureKelvin,
                    packet.soluteMassKilograms);
                if (surfaceFlowTarget->cellDissolvedSoluteMassKilogramsPerSquareMeter == nullptr) {
                    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount;
                         ++speciesIndex) {
                        world::accumulate(externalSoluteSums[speciesIndex], packet.soluteMassKilograms[speciesIndex]);
                    }
                }
            } else {
                world::accumulate(externalFluidSum, packet.fluidMassKilograms);
                world::accumulate(externalFluidByRowSums[packet.carrierFluidPropertyRowIndex],
                                  packet.fluidMassKilograms);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    world::accumulate(externalSoluteSums[speciesIndex], packet.soluteMassKilograms[speciesIndex]);
                }
            }
        }
    }

    boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += world::combined(externalFluidSum);
    internalPhaseTransfersInOut.baseTransfers.solidifiedCarrierFluidMassKilograms += world::combined(solidifiedSum);
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        boundaryFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] +=
            world::combined(externalFluidByRowSums[rowIndex]);
        internalPhaseTransfersInOut.solidifiedCarrierFluidMassByRowKilograms[rowIndex] +=
            world::combined(solidifiedByRowSums[rowIndex]);
    }
    diagnosticsInOut.springDischargedFluidMassKilograms += world::combined(springFluidSum);
    diagnosticsInOut.springMouthPrecipitatedSolidMassKilograms += world::combined(precipitatedSum);
    diagnosticsInOut.springMouthSolidifiedFluidMassKilograms += world::combined(solidifiedSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(externalSoluteSums[speciesIndex]);
        internalPhaseTransfersInOut.baseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex] +=
            world::combined(precipitatedSoluteSums[speciesIndex]);
        internalPhaseTransfersInOut.baseTransfers.solidifiedSoluteMassKilograms[speciesIndex] +=
            world::combined(solidifiedSoluteSums[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
