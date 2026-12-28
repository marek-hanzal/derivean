#include "stratified-daytime-coupling/fn/InternalCoupledSurfaceFlowStep.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

bool advanceCoupledSurfaceFlowHydrodynamics(CoupledSurfaceFlowTarget& target, double stepDeltaSeconds,
                                            std::uint32_t substepCount, core::WorkQueue* workQueue,
                                            CoupledDaytimeBoundaryFluxes& stageFluxesInOut,
                                            CoupledDaytimePhaseTransfers& stagePhaseTransfersInOut,
                                            simulation::surfaceFlow::SurfaceFlowLedger& ledgerOut) {
    if (target.carrierFluidPropertyRowIndex >= stratifiedContinuum::maximumCarrierFluidRows) {
        return false;
    }
    const std::uint32_t clampedSubsteps = std::max<std::uint32_t>(substepCount, 1U);
    const double substepDurationSeconds = stepDeltaSeconds / static_cast<double>(clampedSubsteps);
    simulation::surfaceFlow::SurfaceFlowWorkspace workspace{};
    std::vector<simulation::surfaceFlow::SurfaceFlowLedger> substepLedgers;
    substepLedgers.reserve(clampedSubsteps);

    const std::size_t cellCount = target.state->cells.size();
    std::vector<double> preStepMobileVolumes(cellCount, 0.0);

    const auto measureFlowMasses = [&](double& mobileMassOut, double& accretedMassOut, bool recordVolumes) noexcept {
        world::CompensatedSum mobileSum{};
        world::CompensatedSum accretedSum{};
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cell = target.state->cells[cellIndex];
            const double cellArea = std::max(target.graph->cellAreasSquareMeters[cellIndex], 0.0);
            const double density = std::max(cell.densityKilogramsPerCubicMeter, 1.0);
            const double mobileVolume = std::max(cell.mobileDepthMeters, 0.0) * cellArea;
            if (recordVolumes) {
                preStepMobileVolumes[cellIndex] = mobileVolume;
            }
            world::accumulate(mobileSum, mobileVolume * density);
            world::accumulate(accretedSum, std::max(cell.accretedBedThicknessMeters, 0.0) * cellArea * density);
        }
        mobileMassOut = world::combined(mobileSum);
        accretedMassOut = world::combined(accretedSum);
    };

    const std::uint32_t flowFluidRow = target.carrierFluidPropertyRowIndex;
    for (std::uint32_t substepIndex = 0U; substepIndex < clampedSubsteps; ++substepIndex) {
        double preMobileMass = 0.0;
        double preAccretedMass = 0.0;
        measureFlowMasses(preMobileMass, preAccretedMass, true);

        auto summary = simulation::surfaceFlow::evolveSurfaceFlowWithFluxes(
            *target.graph, *target.state, substepDurationSeconds, target.solverConfiguration, workspace, {}, workQueue);
        if (!summary) {
            return false;
        }
        advectSurfaceFlowSolutesAlongEdges(target, preStepMobileVolumes, summary->edgeVolumeFluxesCubicMeters,
                                           workspace.boundaryVolumeFluxesCubicMeters, stageFluxesInOut);

        double postMobileMass = 0.0;
        double postAccretedMass = 0.0;
        measureFlowMasses(postMobileMass, postAccretedMass, false);
        const double accretedDeltaMass = postAccretedMass - preAccretedMass;
        if (std::abs(accretedDeltaMass) > 0.0) {
            stagePhaseTransfersInOut.baseTransfers.solidifiedCarrierFluidMassKilograms += accretedDeltaMass;
            stagePhaseTransfersInOut.solidifiedCarrierFluidMassByRowKilograms[flowFluidRow] += accretedDeltaMass;
        }

        bool hasAnyCellBoundaryFlux = std::abs(summary->ledger.boundaryVolumeFluxCubicMeters) > 0.0;
        if (!hasAnyCellBoundaryFlux) {
            for (const double boundaryVolumeFlux : workspace.boundaryVolumeFluxesCubicMeters) {
                if (boundaryVolumeFlux != 0.0) {
                    hasAnyCellBoundaryFlux = true;
                    break;
                }
            }
        }
        if (hasAnyCellBoundaryFlux) {
            // Subtract the SWE solver's own mass conservation residual so verifyCoupledDaytimeMassConservation
            // genuinely enforces parameters.conservationRelativeTolerance on open-boundary substeps.
            const double openBoundaryFluidMassDelta =
                ((postMobileMass + postAccretedMass) - (preMobileMass + preAccretedMass)) -
                summary->ledger.massConservationResidualKilograms;
            stageFluxesInOut.surfaceFlowOpenBoundaryFluidMassKilograms += openBoundaryFluidMassDelta;
            stageFluxesInOut.surfaceFlowOpenBoundaryFluidMassByRowKilograms[flowFluidRow] += openBoundaryFluidMassDelta;
        }
        substepLedgers.push_back(summary->ledger);
    }

    ledgerOut = simulation::surfaceFlow::combineSurfaceFlowLedgers(substepLedgers);
    return true;
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
