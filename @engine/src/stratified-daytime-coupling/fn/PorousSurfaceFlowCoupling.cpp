#include "stratified-daytime-coupling/fn/PorousSurfaceFlowCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalOutcropSpringSeepage.hpp"
#include "stratified-daytime-coupling/fn/InternalSurfaceInfiltrationStage.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void advancePorousSurfaceFlowCoupling(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                      CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                      const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds,
                                      core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                      StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut,
                                      PorousSurfaceCouplingDiagnostics& diagnosticsInOut) {
    if (volume.spans.empty() || !(stepDeltaSeconds > 0.0)) {
        return;
    }
    detail::applyAtmosphericRainfallInfiltration(volume, catalog, surfaceFlowTarget, parameters, stepDeltaSeconds,
                                                 workQueue, boundaryFluxesInOut, diagnosticsInOut);
    detail::applySurfaceFlowInfiltrationAndBankImbibition(volume, catalog, surfaceFlowTarget, parameters,
                                                          stepDeltaSeconds, workQueue, diagnosticsInOut);
    if (!parameters.enablePerchedSpringSeepage) {
        return;
    }

    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const bool hasValidFlow = surfaceFlowTarget != nullptr && surfaceFlowTarget->isValid();
    std::vector<std::vector<detail::SpringDischargePacket>> packetsByColumn(columnCount);
    std::vector<StratifiedInternalPhaseTransfers> phaseTransfersByColumn(columnCount);
    std::vector<double> precipitatedByColumn(columnCount, 0.0);
    std::vector<double> solidifiedByColumn(columnCount, 0.0);

    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        detail::evaluateColumnOutcropSpringDischarges(
            columnIndex, volume, catalog, surfaceFlowTarget, parameters, stepDeltaSeconds, packetsByColumn[columnIndex],
            phaseTransfersByColumn[columnIndex], precipitatedByColumn[columnIndex], solidifiedByColumn[columnIndex]);
    });

    world::CompensatedSum springFluidSum{};
    world::CompensatedSum externalFluidSum{};
    world::CompensatedSum precipitatedSum{};
    world::CompensatedSum solidifiedSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> externalSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> precipitatedSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> solidifiedSoluteSums{};

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        world::accumulate(precipitatedSum, precipitatedByColumn[columnIndex]);
        world::accumulate(solidifiedSum, solidifiedByColumn[columnIndex]);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(precipitatedSoluteSums[speciesIndex],
                              phaseTransfersByColumn[columnIndex].precipitatedSoluteToSolidMassKilograms[speciesIndex]);
            world::accumulate(solidifiedSoluteSums[speciesIndex],
                              phaseTransfersByColumn[columnIndex].solidifiedSoluteMassKilograms[speciesIndex]);
        }
        for (const auto& packet : packetsByColumn[columnIndex]) {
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
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    world::accumulate(externalSoluteSums[speciesIndex], packet.soluteMassKilograms[speciesIndex]);
                }
            }
        }
    }

    boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += world::combined(externalFluidSum);
    internalPhaseTransfersInOut.solidifiedCarrierFluidMassKilograms += world::combined(solidifiedSum);
    diagnosticsInOut.springDischargedFluidMassKilograms += world::combined(springFluidSum);
    diagnosticsInOut.springMouthPrecipitatedSolidMassKilograms += world::combined(precipitatedSum);
    diagnosticsInOut.springMouthSolidifiedFluidMassKilograms += world::combined(solidifiedSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(externalSoluteSums[speciesIndex]);
        internalPhaseTransfersInOut.precipitatedSoluteToSolidMassKilograms[speciesIndex] +=
            world::combined(precipitatedSoluteSums[speciesIndex]);
        internalPhaseTransfersInOut.solidifiedSoluteMassKilograms[speciesIndex] +=
            world::combined(solidifiedSoluteSums[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
