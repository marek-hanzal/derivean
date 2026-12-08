// One host-boundary crossing verifies all authoritative GPU resources through a single injected failure and retry (313 lines).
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

bool verifyReanchorPipelineRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C5d (#111 review P2 shift-pipeline failure with both upload buffers valid):
    // The same boundary crossing with a 0->8 m step and +120 K mantle delta, hiding only
    // surfaceFluidShiftPipeline on Frame 1 while both surfacePlanetPatchUploadBuffer and
    // surfaceAnchorInteriorUploadBuffer remain valid. Verifies zero GPU copy pass is recorded to
    // surfaceAnchorInteriorBuffer on shift failure (GPU interior column stays bit-identical to
    // the departing anchor rather than jumping +120 K to the target anchor), and Frame 2 retry
    // matches a clean uninterrupted reference bit-for-bit across VRAM, interior column, ledger,
    // probe generation, and shift history.
    engine::world::SimulationWorldState cleanPipelineWorld{};
    engine::world::SimulationWorldState faultPipelineWorld{};
    render::simulation::GpuSimulationResources cleanPipelineResources{};
    render::simulation::GpuSimulationResources faultPipelineResources{};
    render::simulation::SurfaceRegionPersistenceState cleanPipelinePersistence{};
    render::simulation::SurfaceRegionPersistenceState faultPipelinePersistence{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanPipelineInitialCells;
    std::vector<engine::gpu::GpuSurfaceCellState> faultPipelineInitialCells;
    if (!prepareSteppedInteriorWorld(
            graphicsDevice,
            cleanPipelineWorld,
            cleanPipelineResources,
            cleanPipelinePersistence,
            cleanPipelineInitialCells
        ) ||
        !prepareSteppedInteriorWorld(
            graphicsDevice,
            faultPipelineWorld,
            faultPipelineResources,
            faultPipelinePersistence,
            faultPipelineInitialCells
        )) {
        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
        return false;
    }

    bool cleanPipelineBaselineProbe = false;
    bool faultPipelineBaselineProbe = false;
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            cleanPipelineResources,
            cleanPipelinePersistence,
            cleanPipelineWorld,
            0.0,
            steppedInteriorProbeOriginMeters,
            steppedInteriorProbeDirectionUnit,
            cleanPipelineBaselineProbe
        ) ||
        !dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            faultPipelineResources,
            faultPipelinePersistence,
            faultPipelineWorld,
            0.0,
            steppedInteriorProbeOriginMeters,
            steppedInteriorProbeDirectionUnit,
            faultPipelineBaselineProbe
        ) ||
        !cleanPipelineBaselineProbe || !faultPipelineBaselineProbe) {
        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> departingSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn departingInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        departingBoundaryLedger{};
    if (!render::simulation::downloadActiveSurfaceAndLedger(
            faultPipelineResources,
            departingSurfaceCells,
            departingBoundaryLedger,
            departingInteriorColumn
        )) {
        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
        return false;
    }

    const auto departingAnchor = faultPipelineWorld.surfaceAnchor;
    const std::uint32_t departingSurfaceBufferIndex = faultPipelineResources.activeSurfaceBufferIndex;

    engine::world::moveSurfaceCameraAndReanchor(cleanPipelineWorld, 4.0f, 0.0f, 0.0f);
    engine::world::moveSurfaceCameraAndReanchor(faultPipelineWorld, 4.0f, 0.0f, 0.0f);

    bool cleanPipelineShiftProbe = false;
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            cleanPipelineResources,
            cleanPipelinePersistence,
            cleanPipelineWorld,
            0.0,
            steppedInteriorProbeOriginMeters,
            steppedInteriorProbeDirectionUnit,
            cleanPipelineShiftProbe
        ) ||
        !cleanPipelineShiftProbe) {
        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
        return false;
    }

    // Fault Frame 1: keep BOTH upload buffers valid and hide ONLY surfaceFluidShiftPipeline.
    const bool bothUploadBuffersValid =
        (faultPipelineResources.surfacePlanetPatchUploadBuffer != nullptr) &&
        (faultPipelineResources.surfaceAnchorInteriorUploadBuffer != nullptr);
    SDL_GPUComputePipeline* savedShiftPipeline = faultPipelineResources.surfaceFluidShiftPipeline;
    faultPipelineResources.surfaceFluidShiftPipeline = nullptr;
    bool faultPipelineFrame1Probe = true;
    const bool faultPipelineFrame1Dispatched = dispatchSubmitAndHarvestProbe(
        graphicsDevice,
        faultPipelineResources,
        faultPipelinePersistence,
        faultPipelineWorld,
        0.0,
        steppedInteriorProbeOriginMeters,
        steppedInteriorProbeDirectionUnit,
        faultPipelineFrame1Probe
    );
    faultPipelineResources.surfaceFluidShiftPipeline = savedShiftPipeline;

    render::simulation::SurfaceAnchorInteriorColumn afterPipelineFaultInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        afterPipelineFaultBoundaryLedger{};
    std::vector<engine::gpu::GpuSurfaceCellState> afterPipelineFaultSurfaceCells;
    const bool pipelineFaultFrame1Untouched =
        bothUploadBuffersValid &&
        faultPipelineFrame1Dispatched &&
        !faultPipelineFrame1Probe &&
        std::abs(faultPipelineWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
        faultPipelineResources.activeSurfaceBufferIndex == departingSurfaceBufferIndex &&
        faultPipelinePersistence.activeRegionHistory.appliedShifts.empty() &&
        anchorsMatchExactly(
            faultPipelinePersistence.activeRegionHistory.currentAnchor, departingAnchor
        ) &&
        faultPipelineWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultPipelineResources,
            afterPipelineFaultSurfaceCells,
            afterPipelineFaultBoundaryLedger,
            afterPipelineFaultInteriorColumn
        ) &&
        std::memcmp(
            &afterPipelineFaultInteriorColumn,
            &departingInteriorColumn,
            sizeof(departingInteriorColumn)
        ) == 0 &&
        std::memcmp(
            afterPipelineFaultBoundaryLedger.data(),
            departingBoundaryLedger.data(),
            sizeof(departingBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            afterPipelineFaultSurfaceCells.data(),
            departingSurfaceCells.data(),
            departingSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    if (!pipelineFaultFrame1Untouched) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5d shift-pipeline fault frame 1): "
            "probe=%d pendingEast=%.4f shifts=%zu probeGeneration=%llu "
            "departingMantle=%.5f K afterFaultMantle=%.5f K\n",
            faultPipelineFrame1Probe ? 1 : 0,
            faultPipelineWorld.pendingGpuShiftEastMeters,
            faultPipelinePersistence.activeRegionHistory.appliedShifts.size(),
            static_cast<unsigned long long>(
                faultPipelineWorld.latestSurfaceProbeResult.probeAnchorGeneration
            ),
            static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaHigh) +
                static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaLow),
            static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaHigh) +
                static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaLow)
        );
        render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
        render::simulation::releaseGpuSimulationResources(faultPipelineResources);
        return false;
    }

    // Fault Frame 2 retry with restored shift pipeline: must match clean reference bit-for-bit.
    bool faultPipelineFrame2Probe = false;
    const bool faultPipelineFrame2Dispatched = dispatchSubmitAndHarvestProbe(
        graphicsDevice,
        faultPipelineResources,
        faultPipelinePersistence,
        faultPipelineWorld,
        0.0,
        steppedInteriorProbeOriginMeters,
        steppedInteriorProbeDirectionUnit,
        faultPipelineFrame2Probe
    );
    render::simulation::SurfaceAnchorInteriorColumn cleanPipelineFinalInteriorColumn{};
    render::simulation::SurfaceAnchorInteriorColumn faultPipelineFinalInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanPipelineFinalBoundaryLedger{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        faultPipelineFinalBoundaryLedger{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanPipelineFinalSurfaceCells;
    std::vector<engine::gpu::GpuSurfaceCellState> faultPipelineFinalSurfaceCells;

    const bool pipelineRetryMatchesCleanBitExact =
        faultPipelineFrame2Dispatched &&
        faultPipelineFrame2Probe &&
        std::abs(faultPipelineWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
        faultPipelinePersistence.activeRegionHistory.appliedShifts.size() == 1U &&
        faultPipelinePersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn &&
        anchorsMatchExactly(
            faultPipelinePersistence.activeRegionHistory.currentAnchor,
            faultPipelineWorld.surfaceAnchor
        ) &&
        faultPipelineWorld.latestSurfaceProbeResult.probeAnchorGeneration == 2ULL &&
        std::abs(faultPipelineWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f) <
            1.0e-4f &&
        render::simulation::downloadActiveSurfaceAndLedger(
            cleanPipelineResources,
            cleanPipelineFinalSurfaceCells,
            cleanPipelineFinalBoundaryLedger,
            cleanPipelineFinalInteriorColumn
        ) &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultPipelineResources,
            faultPipelineFinalSurfaceCells,
            faultPipelineFinalBoundaryLedger,
            faultPipelineFinalInteriorColumn
        ) &&
        std::memcmp(
            &faultPipelineFinalInteriorColumn,
            &cleanPipelineFinalInteriorColumn,
            sizeof(cleanPipelineFinalInteriorColumn)
        ) == 0 &&
        std::abs(
            (static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaHigh) +
             static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaLow)) -
            (static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaHigh) +
             static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaLow)) -
            120.0
        ) < 1.0e-2 &&
        std::memcmp(
            faultPipelineFinalBoundaryLedger.data(),
            cleanPipelineFinalBoundaryLedger.data(),
            sizeof(cleanPipelineFinalBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            faultPipelineFinalSurfaceCells.data(),
            cleanPipelineFinalSurfaceCells.data(),
            cleanPipelineFinalSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    std::printf(
        "[test-gpu] #111 review P2 C5d shift-pipeline failure & retry: "
        "departingMantle=%.5f K -> afterFault=%.5f K -> afterRetry=%.5f K (clean=%.5f K) | "
        "bitExactVsClean=%d\n",
        static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(departingInteriorColumn.mantleTemperatureDeltaLow),
        static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(afterPipelineFaultInteriorColumn.mantleTemperatureDeltaLow),
        static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(faultPipelineFinalInteriorColumn.mantleTemperatureDeltaLow),
        static_cast<double>(cleanPipelineFinalInteriorColumn.mantleTemperatureDeltaHigh) +
            static_cast<double>(cleanPipelineFinalInteriorColumn.mantleTemperatureDeltaLow),
        pipelineRetryMatchesCleanBitExact ? 1 : 0
    );
    render::simulation::releaseGpuSimulationResources(cleanPipelineResources);
    render::simulation::releaseGpuSimulationResources(faultPipelineResources);
    if (!pipelineRetryMatchesCleanBitExact) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5d shift-pipeline retry diverged from clean reference!)\n"
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
