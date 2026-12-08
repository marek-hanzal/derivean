#include "GpuContractTests.hpp"

#include "clock/replay/BudgetedReplayScenarios.hpp"

#include <cstdio>

namespace derivean::application::test {

bool verifyBudgetedReplayFrameTime74(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace replay_contract;

    ReplayDetourTiming shortDetour;
    ReplayDetourTiming longDetour;
    ReplayShiftTiming shift;
    ReplayRedirectTiming redirect;
    if (!verifyDetourReplayTiming(graphicsDevice, shortDetour, longDetour) ||
        !verifyDepartureCaptureTiming(graphicsDevice, shift) ||
        !verifyQueuedRedirectTiming(graphicsDevice, redirect) ||
        !verifyUninitializedLandingRollback(graphicsDevice) ||
        !verifyLiveLandingRollbackParity(graphicsDevice) ||
        !verifyLandingInteriorUploadRollback(graphicsDevice) ||
        !verifyLandingSpatialUploadRollback(graphicsDevice) ||
        !verifyPausedReanchorProbeRollback(graphicsDevice) ||
        !verifyLiveReanchorEvolutionRollback(graphicsDevice) ||
        !verifyReanchorInteriorUploadRollback(graphicsDevice) ||
        !verifyReanchorPipelineRollback(graphicsDevice) ||
        !verifyReanchorLedgerCommitRollback(graphicsDevice) ||
        !verifyDepartureCapturePartialOverwrite(graphicsDevice) ||
        !verifyArrivalGroundProbe(graphicsDevice) ||
        !verifyArrivalTeleportProbe(graphicsDevice) ||
        !verifyResetGroundProbeRetry(graphicsDevice) ||
        !verifyProbeWireLayout(graphicsDevice) ||
        !verifyReplayFenceTiming(graphicsDevice) ||
        !verifyReplayFrameBudget(graphicsDevice) ||
        !verifyLongReplayHistoryPreparation()) {
        return false;
    }

    if (!verifyBoundedReplayLedger137(graphicsDevice)) {
        return false;
    }

    std::printf(
        "[test-gpu] #74 budgeted replay timings: 320-step (tr=%.2f ms, max=%.2f ms, f=%d) | 1280-step (tr=%.2f ms, max=%.2f ms, f=%d) | 256-shift (tr=%.2f ms, prepMax=%.2f ms, gpuMax=%.2f ms, max=%.2f ms, f=%d) | 120-redirect (prepMax=%.2f ms, gpuMax=%.2f ms, totalMax=%.2f ms, f=%d, worstFrame=f%d[ev=%u enc=%.2f sub=%.2f wait=%.2f trk=%.2f])\n",
        shortDetour.transitionMilliseconds, shortDetour.worstFrameMilliseconds, shortDetour.frameCount,
        longDetour.transitionMilliseconds, longDetour.worstFrameMilliseconds, longDetour.frameCount,
        shift.transitionMilliseconds, shift.worstPreparationMilliseconds, shift.worstGpuStepMilliseconds, shift.worstFrameMilliseconds, shift.frameCount,
        redirect.worstPreparationMilliseconds, redirect.worstGpuStepMilliseconds, redirect.worstFrameMilliseconds, redirect.frameCount,
        redirect.worstFrameIndex, redirect.worstFrameEventCount,
        redirect.worstFrameEncodeMilliseconds, redirect.worstFrameSubmitMilliseconds, redirect.worstFrameWaitMilliseconds, redirect.worstFrameTrackMilliseconds
    );
    if (shortDetour.transitionMilliseconds > 80.0 || longDetour.transitionMilliseconds > 80.0 ||
        shortDetour.worstFrameMilliseconds > 80.0 || longDetour.worstFrameMilliseconds > 80.0 ||
        shift.transitionMilliseconds > 50.0 || shift.worstFrameMilliseconds > 30.0 || shift.frameCount < 30 ||
        redirect.worstPreparationMilliseconds > 30.0 || redirect.worstGpuStepMilliseconds > 30.0 ||
        redirect.worstFrameMilliseconds > 30.0 || redirect.frameCount < 170 ||
        shortDetour.frameCount < 10 || longDetour.frameCount < 40) {
        std::fprintf(stderr, "[test-gpu] FAILED (#74): budgeted replay exceeded frame-time bounds!\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test
