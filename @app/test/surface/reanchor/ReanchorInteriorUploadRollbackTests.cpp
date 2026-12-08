// One host-boundary crossing verifies all authoritative GPU resources through a single injected failure and retry (259 lines).
#include "clock/replay/BudgetedReplayScenarios.hpp"
#include "surface/reanchor/LiveShiftRollbackFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/fn/ReadSurfaceDomainLedger.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyReanchorInteriorUploadRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C5c (#111 review P2 live counterpart of C4): A 4 m eastward shift crossing an SCVT host boundary
    // over a 0->8 m step, with +120 K in the destination mantle and its upload buffer hidden.
    // Must defer the shift, anchor commit, ledger update, interior upload, and probe dispatch
    // until Frame 2 retry, then match a clean uninterrupted reference run bit-for-bit across
    // GPU interior column, GPU boundary ledger, GPU surface VRAM, probe, and shift history.
    engine::world::SimulationWorldState cleanInteriorWorld{};
    engine::world::SimulationWorldState faultInteriorWorld{};
    render::simulation::GpuSimulationResources cleanInteriorResources{};
    render::simulation::GpuSimulationResources faultInteriorResources{};
    render::simulation::SurfaceRegionPersistenceState cleanInteriorPersistence{};
    render::simulation::SurfaceRegionPersistenceState faultInteriorPersistence{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanInitialCells;
    std::vector<engine::gpu::GpuSurfaceCellState> faultInitialCells;
    if (!prepareSteppedInteriorWorld(
            graphicsDevice,
            cleanInteriorWorld, cleanInteriorResources, cleanInteriorPersistence, cleanInitialCells
        ) ||
        !prepareSteppedInteriorWorld(
            graphicsDevice,
            faultInteriorWorld, faultInteriorResources, faultInteriorPersistence, faultInitialCells
        )) {
        render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
        render::simulation::releaseGpuSimulationResources(faultInteriorResources);
        return false;
    }

    bool cleanBaselineProbe = false;
    bool faultBaselineProbe = false;
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            cleanInteriorResources, cleanInteriorPersistence, cleanInteriorWorld,
            0.0, steppedInteriorProbeOriginMeters, steppedInteriorProbeDirectionUnit, cleanBaselineProbe
        ) ||
        !dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            faultInteriorResources, faultInteriorPersistence, faultInteriorWorld,
            0.0, steppedInteriorProbeOriginMeters, steppedInteriorProbeDirectionUnit, faultBaselineProbe
        ) ||
        !cleanBaselineProbe || !faultBaselineProbe) {
        render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
        render::simulation::releaseGpuSimulationResources(faultInteriorResources);
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> preShiftSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn preShiftInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        preShiftBoundaryLedger{};
    if (!render::simulation::downloadActiveSurfaceAndLedger(
            faultInteriorResources,
            preShiftSurfaceCells,
            preShiftBoundaryLedger,
            preShiftInteriorColumn
        )) {
        render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
        render::simulation::releaseGpuSimulationResources(faultInteriorResources);
        return false;
    }

    const auto initialAnchor = faultInteriorWorld.surfaceAnchor;
    const std::uint32_t initialBufferIndex = faultInteriorResources.activeSurfaceBufferIndex;

    engine::world::moveSurfaceCameraAndReanchor(cleanInteriorWorld, 4.0f, 0.0f, 0.0f);
    engine::world::moveSurfaceCameraAndReanchor(faultInteriorWorld, 4.0f, 0.0f, 0.0f);

    // Clean reference commits immediately on Frame 1.
    bool cleanShiftProbe = false;
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            cleanInteriorResources, cleanInteriorPersistence, cleanInteriorWorld,
            0.0, steppedInteriorProbeOriginMeters, steppedInteriorProbeDirectionUnit, cleanShiftProbe
        ) ||
        !cleanShiftProbe) {
        render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
        render::simulation::releaseGpuSimulationResources(faultInteriorResources);
        return false;
    }

    // Fault Frame 1: hide ONLY surfaceAnchorInteriorUploadBuffer during live shift attempt.
    SDL_GPUTransferBuffer* savedInteriorUploadBuffer =
        faultInteriorResources.surfaceAnchorInteriorUploadBuffer;
    faultInteriorResources.surfaceAnchorInteriorUploadBuffer = nullptr;
    bool faultFrame1Probe = true;
    const bool faultFrame1Dispatched = dispatchSubmitAndHarvestProbe(
        graphicsDevice,
        faultInteriorResources, faultInteriorPersistence, faultInteriorWorld,
        0.0, steppedInteriorProbeOriginMeters, steppedInteriorProbeDirectionUnit, faultFrame1Probe
    );
    faultInteriorResources.surfaceAnchorInteriorUploadBuffer = savedInteriorUploadBuffer;

    render::simulation::SurfaceAnchorInteriorColumn afterFaultInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        afterFaultBoundaryLedger{};
    std::vector<engine::gpu::GpuSurfaceCellState> afterFaultSurfaceCells;
    const bool faultFrame1Untouched =
        faultFrame1Dispatched &&
        !faultFrame1Probe &&
        std::abs(faultInteriorWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
        faultInteriorResources.activeSurfaceBufferIndex == initialBufferIndex &&
        faultInteriorPersistence.activeRegionHistory.appliedShifts.empty() &&
        anchorsMatchExactly(faultInteriorPersistence.activeRegionHistory.currentAnchor, initialAnchor) &&
        faultInteriorWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultInteriorResources,
            afterFaultSurfaceCells,
            afterFaultBoundaryLedger,
            afterFaultInteriorColumn
        ) &&
        std::memcmp(&afterFaultInteriorColumn, &preShiftInteriorColumn, sizeof(preShiftInteriorColumn)) == 0 &&
        std::memcmp(
            afterFaultBoundaryLedger.data(),
            preShiftBoundaryLedger.data(),
            sizeof(preShiftBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            afterFaultSurfaceCells.data(),
            preShiftSurfaceCells.data(),
            preShiftSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    if (!faultFrame1Untouched) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5c interior-upload fault frame 1): probe=%d pendingEast=%.4f shifts=%zu probeGen=%llu\n",
            faultFrame1Probe ? 1 : 0,
            faultInteriorWorld.pendingGpuShiftEastMeters,
            faultInteriorPersistence.activeRegionHistory.appliedShifts.size(),
            static_cast<unsigned long long>(faultInteriorWorld.latestSurfaceProbeResult.probeAnchorGeneration)
        );
        render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
        render::simulation::releaseGpuSimulationResources(faultInteriorResources);
        return false;
    }

    // Fault Frame 2 retry with restored interior staging buffer: must match clean reference bit-for-bit.
    bool faultFrame2Probe = false;
    const bool faultFrame2Dispatched = dispatchSubmitAndHarvestProbe(
        graphicsDevice,
        faultInteriorResources, faultInteriorPersistence, faultInteriorWorld,
        0.0, steppedInteriorProbeOriginMeters, steppedInteriorProbeDirectionUnit, faultFrame2Probe
    );
    render::simulation::SurfaceAnchorInteriorColumn cleanFinalInteriorColumn{};
    render::simulation::SurfaceAnchorInteriorColumn faultFinalInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanFinalBoundaryLedger{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        faultFinalBoundaryLedger{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanFinalSurfaceCells;
    std::vector<engine::gpu::GpuSurfaceCellState> faultFinalSurfaceCells;

    const bool retryMatchesCleanBitExact =
        faultFrame2Dispatched &&
        faultFrame2Probe &&
        std::abs(faultInteriorWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
        faultInteriorPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
        faultInteriorPersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn &&
        anchorsMatchExactly(
            faultInteriorPersistence.activeRegionHistory.currentAnchor,
            faultInteriorWorld.surfaceAnchor
        ) &&
        faultInteriorWorld.latestSurfaceProbeResult.probeAnchorGeneration == 2ULL &&
        std::abs(faultInteriorWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f) < 1.0e-4f &&
        render::simulation::downloadActiveSurfaceAndLedger(
            cleanInteriorResources,
            cleanFinalSurfaceCells,
            cleanFinalBoundaryLedger,
            cleanFinalInteriorColumn
        ) &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultInteriorResources,
            faultFinalSurfaceCells,
            faultFinalBoundaryLedger,
            faultFinalInteriorColumn
        ) &&
        std::memcmp(&faultFinalInteriorColumn, &cleanFinalInteriorColumn, sizeof(cleanFinalInteriorColumn)) == 0 &&
        std::abs(
            (static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaHigh) +
             static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaLow)) -
            (static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaHigh) +
             static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaLow)) -
            120.0
        ) < 1.0e-2 &&
        std::memcmp(
            faultFinalBoundaryLedger.data(),
            cleanFinalBoundaryLedger.data(),
            sizeof(cleanFinalBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            faultFinalSurfaceCells.data(),
            cleanFinalSurfaceCells.data(),
            cleanFinalSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    std::printf(
        "[test-gpu] #111 review P2 C5c live interior-upload failure & retry: "
        "preMantle=%.5f K -> afterRetry=%.5f K (clean=%.5f K) | updatesInterior=%d | bitExactVsClean=%d\n",
        static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(preShiftInteriorColumn.mantleTemperatureDeltaLow),
        static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(faultFinalInteriorColumn.mantleTemperatureDeltaLow),
        static_cast<double>(cleanFinalInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(cleanFinalInteriorColumn.mantleTemperatureDeltaLow),
        (faultInteriorPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
         faultInteriorPersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn)
            ? 1
            : 0,
        retryMatchesCleanBitExact ? 1 : 0
    );
    render::simulation::releaseGpuSimulationResources(cleanInteriorResources);
    render::simulation::releaseGpuSimulationResources(faultInteriorResources);
    if (!retryMatchesCleanBitExact) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5c live interior-upload retry diverged from clean reference!)\n"
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
