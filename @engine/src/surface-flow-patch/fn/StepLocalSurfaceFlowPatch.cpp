#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowThermalSkin.hpp"
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"
#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow/fn/AccumulateSurfaceFlowLedger.hpp"
#include "surface-flow/fn/EvolveSurfaceFlow.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <utility>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

void computeLocalSurfaceFlowSubstepSchedule(double deltaSeconds, int& substepCountOut,
                                            double& substepSecondsOut) noexcept {
    const double rawSubsteps = deltaSeconds / defaultLocalFlowMaximumSubstepSeconds;
    const double roundedSubsteps = std::round(rawSubsteps);
    int substepCount = std::max(1, static_cast<int>(std::ceil(rawSubsteps)));
    double substepSeconds = deltaSeconds / static_cast<double>(substepCount);
    if (roundedSubsteps >= 1.0 && std::abs(rawSubsteps - roundedSubsteps) <= 1.0e-9 * roundedSubsteps) {
        substepCount = static_cast<int>(roundedSubsteps);
        substepSeconds = defaultLocalFlowMaximumSubstepSeconds;
    }
    substepCountOut = substepCount;
    substepSecondsOut = substepSeconds;
}

std::expected<simulation::surfaceFlow::SurfaceFlowLedger, std::string> stepLocalSurfaceFlowPatch(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock, double deltaSeconds,
    simulation::surfaceFlow::SurfaceFlowWorkspace* externalWorkspace, core::WorkQueue* workQueue,
    simulation::surfaceFlow::SurfaceFlowState* rollbackStateBuffer, std::uint64_t explicitPatchRevision,
    bool publishSnapshot, std::stop_token cancellation, double astronomicalClockScale) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Local surface-flow step cancelled");
    }
    if (!patch.hasActiveMobileFlow || !std::isfinite(deltaSeconds) || !(deltaSeconds > 0.0)) {
        return simulation::surfaceFlow::SurfaceFlowLedger{
            .availableLiquidDepthMeters = patch.meanAvailableLiquidDepthMeters,
        };
    }
    if (!patch.sharedGraph || !(patch.planetRadiusMeters > 0.0) ||
        !(patch.surfaceGravityMetersPerSecondSquared > 0.0)) {
        return std::unexpected("Local surface-flow patch has invalid graph, radius, or gravity state");
    }

    int substepCount = 1;
    double substepSeconds = deltaSeconds;
    computeLocalSurfaceFlowSubstepSchedule(deltaSeconds, substepCount, substepSeconds);

    // Snapshot pre-step state into a reusable buffer so any failure atomically retains the last valid state
    // without allocating per frame.
    simulation::surfaceFlow::SurfaceFlowState localRollbackState{};
    simulation::surfaceFlow::SurfaceFlowState& previousState =
        rollbackStateBuffer != nullptr ? *rollbackStateBuffer : localRollbackState;
    previousState = patch.state;
    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto previousSkinTemperatures =
        frameArena::makeArenaVector<double>(scratchArena, patch.cellSkinTemperaturesKelvin.size());
    previousSkinTemperatures.assign(patch.cellSkinTemperaturesKelvin.begin(), patch.cellSkinTemperaturesKelvin.end());
    auto previousBreakingFoamFraction =
        frameArena::makeArenaVector<float>(scratchArena, patch.cellBreakingFoamFraction.size());
    previousBreakingFoamFraction.assign(patch.cellBreakingFoamFraction.begin(), patch.cellBreakingFoamFraction.end());
    const double previousElapsedSeconds = patch.localElapsedSeconds;
    const std::uint64_t previousCompletedCanonicalSubsteps = patch.completedCanonicalSubsteps;
    const simulation::time::SimulationClock previousClock = patch.lastSimulationClock;

    simulation::surfaceFlow::SurfaceFlowWorkspace localWorkspace{};
    simulation::surfaceFlow::SurfaceFlowWorkspace& workspace =
        externalWorkspace != nullptr ? *externalWorkspace : localWorkspace;

    auto substepLedgers = frameArena::makeArenaVector<simulation::surfaceFlow::SurfaceFlowLedger>(
        scratchArena, static_cast<std::size_t>(substepCount));
    std::vector<double> scratchDischarges;
    std::vector<float> scratchBreakingFoam;
    PreStepThermalSkinSnapshot preStepSkinSnapshot{};
    simulation::time::SimulationClock stepClock = liveClock;

    const bool useCoupledRadiativeSkin = patch.solverConfiguration.enableThermalEvolution;
    simulation::surfaceFlow::SurfaceFlowConfiguration hydrodynamicConfiguration = patch.solverConfiguration;
    if (useCoupledRadiativeSkin) {
        hydrodynamicConfiguration.enableThermalEvolution = false;
        hydrodynamicConfiguration.enablePhaseExchange = false;
    }

    const auto restoreRollbackState = [&]() {
        patch.state = std::move(previousState);
        patch.cellSkinTemperaturesKelvin.assign(previousSkinTemperatures.begin(), previousSkinTemperatures.end());
        patch.cellBreakingFoamFraction.assign(previousBreakingFoamFraction.begin(), previousBreakingFoamFraction.end());
        patch.localElapsedSeconds = previousElapsedSeconds;
        patch.completedCanonicalSubsteps = previousCompletedCanonicalSubsteps;
        patch.lastSimulationClock = previousClock;
    };

    const double safeAstronomicalClockScale =
        (std::isfinite(astronomicalClockScale) && astronomicalClockScale > 0.0) ? astronomicalClockScale : 1.0;
    const bool isCanonicalSubstep = substepSeconds == defaultLocalFlowMaximumSubstepSeconds;
    for (int substep = 0; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            restoreRollbackState();
            return std::unexpected("Local surface-flow step cancelled");
        }
        if (isCanonicalSubstep) {
            ++patch.completedCanonicalSubsteps;
            patch.localElapsedSeconds =
                static_cast<double>(patch.completedCanonicalSubsteps) * defaultLocalFlowMaximumSubstepSeconds;
        } else {
            patch.localElapsedSeconds += substepSeconds;
        }
        stepClock = simulation::time::advanceSimulationClock(stepClock, substepSeconds * safeAstronomicalClockScale);
        const LocalAstronomicalTidalForcing forcing = evaluateLocalAstronomicalTidalForcing(patch, stepClock);
        advancePatchMomentumPreStep(patch, forcing, substepSeconds, scratchDischarges);
        applyPatchAstronomicalForcing(patch, stepClock, workQueue);
        if (useCoupledRadiativeSkin) {
            capturePreStepThermalSkinSnapshot(patch, preStepSkinSnapshot);
        }
        auto ledger =
            simulation::surfaceFlow::evolveSurfaceFlow(*patch.sharedGraph, patch.state, substepSeconds,
                                                       hydrodynamicConfiguration, workspace, cancellation, workQueue);
        if (!ledger) {
            restoreRollbackState();
            return std::unexpected(std::move(ledger.error()));
        }
        if (useCoupledRadiativeSkin) {
            advancePatchRadiativeSurfaceSkin(patch, preStepSkinSnapshot, workspace, substepSeconds, workQueue, *ledger);
        } else {
            patch.cellSkinTemperaturesKelvin.resize(patch.state.cells.size());
            for (std::size_t cellIndex = 0U; cellIndex < patch.state.cells.size(); ++cellIndex) {
                const auto& cell = patch.state.cells[cellIndex];
                patch.cellSkinTemperaturesKelvin[cellIndex] =
                    patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water
                        ? resolveWaterPatchCellSkinTemperatureKelvin(patch, cellIndex, cell)
                        : cell.temperatureKelvin;
            }
        }
        if (patch.fluidKind == surfaceExplorer::SurfaceFlowFluidKind::Water) {
            advanceTileBreakingFoamFraction(patch, substepSeconds, scratchBreakingFoam);
        }
        ledger->availableLiquidDepthMeters = patch.meanAvailableLiquidDepthMeters;
        substepLedgers.push_back(*ledger);
    }

    simulation::surfaceFlow::SurfaceFlowLedger aggregatedLedger =
        simulation::surfaceFlow::combineSurfaceFlowLedgers(substepLedgers);
    aggregatedLedger.availableLiquidDepthMeters = patch.meanAvailableLiquidDepthMeters;
    if (!std::isfinite(aggregatedLedger.relativeVolumeConservationError) ||
        aggregatedLedger.relativeVolumeConservationError >
            patch.solverConfiguration.volumeConservationRelativeTolerance) {
        restoreRollbackState();
        return std::unexpected(std::format(
            "Local surface-flow multi-substep interval violated volume conservation (relativeError {:.3e} > {:.3e})",
            aggregatedLedger.relativeVolumeConservationError,
            patch.solverConfiguration.volumeConservationRelativeTolerance));
    }

    patch.lastSimulationClock = stepClock;
    // Append per-substep so cumulativeLedger is bitwise invariant across batch chunk boundaries.
    for (const auto& substepLedger : substepLedgers) {
        simulation::surfaceFlow::appendSurfaceFlowLedger(patch.cumulativeLedger, substepLedger);
    }
    markCommittedTileStateDigest(patch);
    if (publishSnapshot) {
        static_cast<void>(publishLocalSurfaceFlowSnapshot(patch, explicitPatchRevision));
    }
    return aggregatedLedger;
}

} // namespace derivean::engine::surfaceFlowPatch
