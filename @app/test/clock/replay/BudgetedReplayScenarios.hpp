#pragma once

#include <cstdint>

namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::replay_contract {

struct ReplayDetourTiming {
    double transitionMilliseconds = 0.0;
    double worstFrameMilliseconds = 0.0;
    int frameCount = 0;
};

struct ReplayShiftTiming {
    double transitionMilliseconds = 0.0;
    double worstPreparationMilliseconds = 0.0;
    double worstGpuStepMilliseconds = 0.0;
    double worstFrameMilliseconds = 0.0;
    int frameCount = 0;
};

struct ReplayRedirectTiming {
    double worstPreparationMilliseconds = 0.0;
    double worstGpuStepMilliseconds = 0.0;
    double worstFrameMilliseconds = 0.0;
    int worstFrameIndex = -1;
    std::uint32_t worstFrameEventCount = 0;
    double worstFrameEncodeMilliseconds = 0.0;
    double worstFrameSubmitMilliseconds = 0.0;
    double worstFrameWaitMilliseconds = 0.0;
    double worstFrameTrackMilliseconds = 0.0;
    int frameCount = 0;
};

bool verifyDetourReplayTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayDetourTiming& shortDetour, ReplayDetourTiming& longDetour);
bool verifyDepartureCaptureTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayShiftTiming& timing);
bool verifyQueuedRedirectTiming(const render::device::GraphicsDevice& graphicsDevice, ReplayRedirectTiming& timing);
bool verifyUninitializedLandingRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLiveLandingRollbackParity(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLandingInteriorUploadRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLandingSpatialUploadRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyPausedReanchorProbeRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLiveReanchorEvolutionRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyReanchorInteriorUploadRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyReanchorPipelineRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyReanchorLedgerCommitRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDepartureCapturePartialOverwrite(const render::device::GraphicsDevice& graphicsDevice);
bool verifyArrivalGroundProbe(const render::device::GraphicsDevice& graphicsDevice);
bool verifyArrivalTeleportProbe(const render::device::GraphicsDevice& graphicsDevice);
bool verifyResetGroundProbeRetry(const render::device::GraphicsDevice& graphicsDevice);
bool verifyProbeWireLayout(const render::device::GraphicsDevice& graphicsDevice);
bool verifyReplayFenceTiming(const render::device::GraphicsDevice& graphicsDevice);
bool verifyReplayFrameBudget(const render::device::GraphicsDevice& graphicsDevice);
bool verifyLongReplayHistoryPreparation();

} // namespace derivean::application::test::replay_contract
