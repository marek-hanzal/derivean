// One host-boundary crossing verifies all authoritative GPU resources through a single injected failure and retry (469 lines).
#include "surface/reanchor/ReanchorLedgerCommitRollbackTests.hpp"
#include "surface/reanchor/LiveShiftRollbackFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "gpu/fn/BuildGpuSurfaceDomains.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SampleContinuousPlanet.hpp"
#include "replay/fn/CommittedSimulationEventLedger.hpp"
#include "gpu/fn/GpuResourceFactory.hpp"
#include "gpu/fn/ReleaseGpuSimulationResources.hpp"
#include "gpu/fn/TransferGpuBuffer.hpp"
#include "surface/fn/TransferSurfaceSnapshot.hpp"
#include "surface/fn/DispatchSurfaceShift.hpp"
#include "thermal/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "thermal/fn/SampleSurfaceInteriorColumn.hpp"
#include "replay/fn/SurfaceRegionReplay.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <thread>
#include <vector>

namespace derivean::application::test::replay_contract {

bool verifyReanchorLedgerCommitRollback(const render::device::GraphicsDevice& graphicsDevice) {
    // C5e (#111 review P2 late commit copy-pass failure & scratch-ledger isolation):
    // The same host boundary crossing and mantle anomaly, keeping all
    // GPU resources valid while recording the shift compute pass + all 4 surfaceLedgerAccumulate
    // compute passes onto a real command buffer, failing ONLY the final commit copy pass, and then
    // SUBMITTING that command buffer to the GPU. Verifies that the 4 ledger accumulate passes
    // genuinely executed into domainBoundaryLedgerScratchBuffer while the live boundary ledger
    // (all 4 domains), live surface cells, and live anchor interior column remain bit-identical to
    // the departing anchor; then verifies Frame 2 retry via production dispatchFrameSimulation
    // matches the clean reference bit-for-bit with zero double-counting, plus preflight deferral
    // when domainBoundaryLedgerScratchBuffer is unavailable.
    engine::world::SimulationWorldState cleanLateCommitWorld{};
    engine::world::SimulationWorldState faultLateCommitWorld{};
    render::simulation::GpuSimulationResources cleanLateCommitResources{};
    render::simulation::GpuSimulationResources faultLateCommitResources{};
    render::simulation::SurfaceRegionPersistenceState cleanLateCommitPersistence{};
    render::simulation::SurfaceRegionPersistenceState faultLateCommitPersistence{};
    std::vector<engine::gpu::GpuSurfaceCellState> cleanLateCommitInitialCells;
    std::vector<engine::gpu::GpuSurfaceCellState> faultLateCommitInitialCells;
    if (!prepareSteppedInteriorWorld(
            graphicsDevice,
            cleanLateCommitWorld,
            cleanLateCommitResources,
            cleanLateCommitPersistence,
            cleanLateCommitInitialCells
        ) ||
        !prepareSteppedInteriorWorld(
            graphicsDevice,
            faultLateCommitWorld,
            faultLateCommitResources,
            faultLateCommitPersistence,
            faultLateCommitInitialCells
        )) {
        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
        return false;
    }

    bool cleanLateBaselineProbe = false;
    bool faultLateBaselineProbe = false;
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            cleanLateCommitResources,
            cleanLateCommitPersistence,
            cleanLateCommitWorld,
            0.0,
            steppedInteriorProbeOriginMeters,
            steppedInteriorProbeDirectionUnit,
            cleanLateBaselineProbe
        ) ||
        !dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            faultLateCommitResources,
            faultLateCommitPersistence,
            faultLateCommitWorld,
            0.0,
            steppedInteriorProbeOriginMeters,
            steppedInteriorProbeDirectionUnit,
            faultLateBaselineProbe
        ) ||
        !cleanLateBaselineProbe || !faultLateBaselineProbe) {
        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> departingLateSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn departingLateInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        departingLateBoundaryLedger{};
    if (!render::simulation::downloadActiveSurfaceAndLedger(
            faultLateCommitResources,
            departingLateSurfaceCells,
            departingLateBoundaryLedger,
            departingLateInteriorColumn
        )) {
        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
        return false;
    }

    const auto departingLateAnchor = faultLateCommitWorld.surfaceAnchor;
    const std::uint32_t departingLateSurfaceBufferIndex =
        faultLateCommitResources.activeSurfaceBufferIndex;
    const auto departingLateRemainderEastMeters =
        faultLateCommitResources.domainShiftRemainderEastMeters;
    const auto departingLateRemainderNorthMeters =
        faultLateCommitResources.domainShiftRemainderNorthMeters;

    engine::world::moveSurfaceCameraAndReanchor(cleanLateCommitWorld, 4.0f, 0.0f, 0.0f);
    engine::world::moveSurfaceCameraAndReanchor(faultLateCommitWorld, 4.0f, 0.0f, 0.0f);

    bool cleanLateShiftProbe = false;
    std::vector<engine::gpu::GpuSurfaceCellState> cleanLateFinalSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn cleanLateFinalInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        cleanLateFinalBoundaryLedger{};
    if (!dispatchSubmitAndHarvestProbe(
            graphicsDevice,
            cleanLateCommitResources,
            cleanLateCommitPersistence,
            cleanLateCommitWorld,
            0.0,
            steppedInteriorProbeOriginMeters,
            steppedInteriorProbeDirectionUnit,
            cleanLateShiftProbe
        ) ||
        !cleanLateShiftProbe ||
        !render::simulation::downloadActiveSurfaceAndLedger(
            cleanLateCommitResources,
            cleanLateFinalSurfaceCells,
            cleanLateFinalBoundaryLedger,
            cleanLateFinalInteriorColumn
        ) ||
        std::abs(cleanLateFinalBoundaryLedger[0U].accountingEventCount - 1.0f) > 1.0e-5f ||
        std::abs(cleanLateFinalBoundaryLedger[1U].accountingEventCount - 1.0f) > 1.0e-5f ||
        std::abs(readSurfaceBoundaryEnthalpyKelvinCubicMeters(cleanLateFinalBoundaryLedger[0U])) <
            1.0f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5e clean reference): D0 events=%.1f enthalpy=%.3f\n",
            cleanLateFinalBoundaryLedger[0U].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(cleanLateFinalBoundaryLedger[0U])
        );
        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
        return false;
    }

    // Fault Frame 1a: Keep ALL GPU resources valid, record the full shift compute pass + all 4
    // ledger accumulate passes into a real command buffer, fail ONLY the final commit copy pass,
    // and submit that command buffer so all recorded compute work actually executes on GPU.
    const auto lateAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        faultLateCommitWorld.planetGrid,
        faultLateCommitWorld.planetConfiguration,
        faultLateCommitWorld.currentPlanetState,
        faultLateCommitWorld.surfaceAnchor.anchorDirection
    );
    const engine::gpu::SurfacePlanetSpatialPatch lateSpatialPatch =
        engine::gpu::sampleSurfacePlanetSpatialPatch(
            faultLateCommitWorld.planetGrid,
            faultLateCommitWorld.planetConfiguration,
            faultLateCommitWorld.currentPlanetState,
            faultLateCommitWorld.surfaceAnchor
        );
    const glm::vec4 lateFallbackState{
        0.0f,
        static_cast<float>(lateAnchorSample.specificEnthalpyEquivalentKelvin),
        static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(
            derivean::simulation::material::resolveThermodynamicMaterialIdentifier(
                faultLateCommitWorld.currentPlanetState.primaryFluidMaterial
            )
        )),
        static_cast<float>(lateAnchorSample.bedrockElevationMeters),
    };
    const render::simulation::SurfaceAnchorInteriorColumn lateHostInteriorColumn =
        render::simulation::sampleAuthoritativeHostInteriorColumn(
            faultLateCommitWorld, faultLateCommitWorld.surfaceAnchor
        );
    const engine::gpu::GpuCrustReliefParams lateCrustReliefParameters =
        engine::gpu::buildSurfaceCrustReliefParams(
            faultLateCommitWorld.planetConfiguration, faultLateCommitWorld.surfaceAnchor
        );

    SDL_GPUCommandBuffer* lateFailureCommandBuffer =
        SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    render::simulation::PreparedSurfaceShiftTransaction preparedShiftTransaction{};
    const double lateFallbackFloorTemperatureKelvin =
        faultLateCommitWorld.planetConfiguration.enableRadiativeCoolingToSpace
            ? std::min(
                  faultLateCommitWorld.planetConfiguration.minimumTemperatureKelvin,
                  faultLateCommitWorld.planetConfiguration.spaceBackgroundTemperatureKelvin
              )
            : faultLateCommitWorld.planetConfiguration.minimumTemperatureKelvin;
    const bool preparedScratchShift =
        (lateFailureCommandBuffer != nullptr) &&
        render::simulation::prepareSurfaceShiftOnScratchBuffers(
            lateFailureCommandBuffer,
            faultLateCommitResources,
            faultLateCommitWorld.pendingGpuShiftEastMeters,
            faultLateCommitWorld.pendingGpuShiftNorthMeters,
            lateFallbackState,
            lateAnchorSample.specificEnthalpyEquivalentKelvin,
            lateAnchorSample.fluidDepthMeters,
            &lateSpatialPatch,
            &lateCrustReliefParameters,
            &lateHostInteriorColumn,
            preparedShiftTransaction,
            lateFallbackFloorTemperatureKelvin
        );
    const bool lateCommitReturnedFalse =
        preparedScratchShift &&
        !render::simulation::commitPreparedSurfaceShift(
            nullptr, faultLateCommitResources, preparedShiftTransaction
        );
    SDL_GPUFence* lateFailureSubmittedFence =
        (lateFailureCommandBuffer != nullptr)
            ? SDL_SubmitGPUCommandBufferAndAcquireFence(lateFailureCommandBuffer)
            : nullptr;
    if (lateFailureSubmittedFence != nullptr) {
        SDL_WaitForGPUFences(
            faultLateCommitResources.gpuDevice, true, &lateFailureSubmittedFence, 1U
        );
        SDL_ReleaseGPUFence(faultLateCommitResources.gpuDevice, lateFailureSubmittedFence);
    }

    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        scratchBoundaryLedgerAfterLateFailure{};
    const std::uint32_t boundaryLedgerByteCount =
        engine::gpu::gpuSurfaceDomainCount *
        static_cast<std::uint32_t>(sizeof(render::simulation::SurfaceDomainLedgerEntry));
    const bool downloadedScratchLedger = render::simulation::downloadBufferBlocking(
        faultLateCommitResources.gpuDevice,
        faultLateCommitResources.domainBoundaryLedgerScratchBuffer,
        faultLateCommitResources.ledgerDownloadBuffer,
        scratchBoundaryLedgerAfterLateFailure.data(),
        boundaryLedgerByteCount
    );

    std::vector<engine::gpu::GpuSurfaceCellState> afterLateFailureSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn afterLateFailureInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        afterLateFailureBoundaryLedger{};
    const bool lateFailurePreservedAllLiveState =
        preparedScratchShift &&
        lateCommitReturnedFalse &&
        (lateFailureSubmittedFence != nullptr) &&
        downloadedScratchLedger &&
        std::memcmp(
            scratchBoundaryLedgerAfterLateFailure.data(),
            cleanLateFinalBoundaryLedger.data(),
            sizeof(cleanLateFinalBoundaryLedger)
        ) == 0 &&
        std::abs(faultLateCommitWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
        faultLateCommitResources.activeSurfaceBufferIndex == departingLateSurfaceBufferIndex &&
        faultLateCommitResources.domainShiftRemainderEastMeters == departingLateRemainderEastMeters &&
        faultLateCommitResources.domainShiftRemainderNorthMeters == departingLateRemainderNorthMeters &&
        faultLateCommitPersistence.activeRegionHistory.appliedShifts.empty() &&
        anchorsMatchExactly(
            faultLateCommitPersistence.activeRegionHistory.currentAnchor, departingLateAnchor
        ) &&
        faultLateCommitWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultLateCommitResources,
            afterLateFailureSurfaceCells,
            afterLateFailureBoundaryLedger,
            afterLateFailureInteriorColumn
        ) &&
        std::memcmp(
            &afterLateFailureInteriorColumn,
            &departingLateInteriorColumn,
            sizeof(departingLateInteriorColumn)
        ) == 0 &&
        std::memcmp(
            afterLateFailureBoundaryLedger.data(),
            departingLateBoundaryLedger.data(),
            sizeof(departingLateBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            afterLateFailureSurfaceCells.data(),
            departingLateSurfaceCells.data(),
            departingLateSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    if (!lateFailurePreservedAllLiveState) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5e late commit copy-pass failure): "
            "prepared=%d commitFailed=%d scratchD0Events=%.1f liveD0Events=%.1f liveD1Events=%.1f "
            "liveD0Enthalpy=%.3f departingMantle=%.5f K afterFaultMantle=%.5f K\n",
            preparedScratchShift ? 1 : 0,
            lateCommitReturnedFalse ? 1 : 0,
            scratchBoundaryLedgerAfterLateFailure[0U].accountingEventCount,
            afterLateFailureBoundaryLedger[0U].accountingEventCount,
            afterLateFailureBoundaryLedger[1U].accountingEventCount,
            readSurfaceBoundaryEnthalpyKelvinCubicMeters(afterLateFailureBoundaryLedger[0U]),
            static_cast<double>(departingLateInteriorColumn.mantleTemperatureDeltaHigh) +
                static_cast<double>(departingLateInteriorColumn.mantleTemperatureDeltaLow),
            static_cast<double>(afterLateFailureInteriorColumn.mantleTemperatureDeltaHigh) +
                static_cast<double>(afterLateFailureInteriorColumn.mantleTemperatureDeltaLow)
        );
        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
        return false;
    }

    // Fault Frame 1b: Hide ONLY domainBoundaryLedgerScratchBuffer during production
    // dispatchFrameSimulation and confirm clean preflight deferral with zero live mutations.
    SDL_GPUBuffer* savedScratchLedgerBuffer =
        faultLateCommitResources.domainBoundaryLedgerScratchBuffer;
    faultLateCommitResources.domainBoundaryLedgerScratchBuffer = nullptr;
    bool scratchUnavailableFrameProbe = true;
    const bool scratchUnavailableFrameDispatched = dispatchSubmitAndHarvestProbe(
        graphicsDevice,
        faultLateCommitResources,
        faultLateCommitPersistence,
        faultLateCommitWorld,
        0.0,
        steppedInteriorProbeOriginMeters,
        steppedInteriorProbeDirectionUnit,
        scratchUnavailableFrameProbe
    );
    faultLateCommitResources.domainBoundaryLedgerScratchBuffer = savedScratchLedgerBuffer;

    std::vector<engine::gpu::GpuSurfaceCellState> afterScratchFaultSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn afterScratchFaultInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        afterScratchFaultBoundaryLedger{};
    const bool scratchUnavailablePreservedAllLiveState =
        scratchUnavailableFrameDispatched &&
        !scratchUnavailableFrameProbe &&
        std::abs(faultLateCommitWorld.pendingGpuShiftEastMeters - 4.0) < 1.0e-9 &&
        faultLateCommitResources.activeSurfaceBufferIndex == departingLateSurfaceBufferIndex &&
        faultLateCommitPersistence.activeRegionHistory.appliedShifts.empty() &&
        faultLateCommitWorld.latestSurfaceProbeResult.probeAnchorGeneration == 1ULL &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultLateCommitResources,
            afterScratchFaultSurfaceCells,
            afterScratchFaultBoundaryLedger,
            afterScratchFaultInteriorColumn
        ) &&
        std::memcmp(
            &afterScratchFaultInteriorColumn,
            &departingLateInteriorColumn,
            sizeof(departingLateInteriorColumn)
        ) == 0 &&
        std::memcmp(
            afterScratchFaultBoundaryLedger.data(),
            departingLateBoundaryLedger.data(),
            sizeof(departingLateBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            afterScratchFaultSurfaceCells.data(),
            departingLateSurfaceCells.data(),
            departingLateSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;
    if (!scratchUnavailablePreservedAllLiveState) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5e missing scratch ledger buffer deferral): "
            "probe=%d pendingEast=%.4f liveD0Events=%.1f\n",
            scratchUnavailableFrameProbe ? 1 : 0,
            faultLateCommitWorld.pendingGpuShiftEastMeters,
            afterScratchFaultBoundaryLedger[0U].accountingEventCount
        );
        render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
        render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
        return false;
    }

    // Fault Frame 2 retry via production dispatchFrameSimulation: must match clean reference
    // bit-for-bit across all surface cells, interior column, and all 4 domains' boundary ledgers.
    bool lateRetryFrameProbe = false;
    const bool lateRetryFrameDispatched = dispatchSubmitAndHarvestProbe(
        graphicsDevice,
        faultLateCommitResources,
        faultLateCommitPersistence,
        faultLateCommitWorld,
        0.0,
        steppedInteriorProbeOriginMeters,
        steppedInteriorProbeDirectionUnit,
        lateRetryFrameProbe
    );
    std::vector<engine::gpu::GpuSurfaceCellState> faultLateFinalSurfaceCells;
    render::simulation::SurfaceAnchorInteriorColumn faultLateFinalInteriorColumn{};
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>
        faultLateFinalBoundaryLedger{};
    const bool lateRetryMatchesCleanBitExact =
        lateRetryFrameDispatched &&
        lateRetryFrameProbe &&
        std::abs(faultLateCommitWorld.pendingGpuShiftEastMeters) < 1.0e-9 &&
        faultLateCommitPersistence.activeRegionHistory.appliedShifts.size() == 1U &&
        faultLateCommitPersistence.activeRegionHistory.appliedShifts[0U].updatesInteriorColumn &&
        anchorsMatchExactly(
            faultLateCommitPersistence.activeRegionHistory.currentAnchor,
            faultLateCommitWorld.surfaceAnchor
        ) &&
        faultLateCommitWorld.latestSurfaceProbeResult.probeAnchorGeneration == 2ULL &&
        std::abs(
            faultLateCommitWorld.latestSurfaceProbeResult.playerFootSurfaceHeightMeters - 8.0f
        ) < 1.0e-4f &&
        render::simulation::downloadActiveSurfaceAndLedger(
            faultLateCommitResources,
            faultLateFinalSurfaceCells,
            faultLateFinalBoundaryLedger,
            faultLateFinalInteriorColumn
        ) &&
        std::memcmp(
            &faultLateFinalInteriorColumn,
            &cleanLateFinalInteriorColumn,
            sizeof(cleanLateFinalInteriorColumn)
        ) == 0 &&
        std::memcmp(
            faultLateFinalBoundaryLedger.data(),
            cleanLateFinalBoundaryLedger.data(),
            sizeof(cleanLateFinalBoundaryLedger)
        ) == 0 &&
        std::memcmp(
            faultLateFinalSurfaceCells.data(),
            cleanLateFinalSurfaceCells.data(),
            cleanLateFinalSurfaceCells.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) == 0;

    std::printf(
        "[test-gpu] #111 review P2 C5e late commit copy-pass failure & retry: "
        "scratchD0=(ev=%.0f, H=%.3f) | liveAfterFaultD0=(ev=%.0f, H=%.3f) | "
        "afterRetryD0=(ev=%.0f, H=%.3f) vs clean=(ev=%.0f, H=%.3f) | bitExactVsClean=%d\n",
        scratchBoundaryLedgerAfterLateFailure[0U].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(scratchBoundaryLedgerAfterLateFailure[0U]),
        afterLateFailureBoundaryLedger[0U].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(afterLateFailureBoundaryLedger[0U]),
        faultLateFinalBoundaryLedger[0U].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(faultLateFinalBoundaryLedger[0U]),
        cleanLateFinalBoundaryLedger[0U].accountingEventCount,
        readSurfaceBoundaryEnthalpyKelvinCubicMeters(cleanLateFinalBoundaryLedger[0U]),
        lateRetryMatchesCleanBitExact ? 1 : 0
    );
    render::simulation::releaseGpuSimulationResources(cleanLateCommitResources);
    render::simulation::releaseGpuSimulationResources(faultLateCommitResources);
    if (!lateRetryMatchesCleanBitExact) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#111 review P2 C5e late commit retry diverged from clean reference!)\n"
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::replay_contract
