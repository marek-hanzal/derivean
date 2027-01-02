#pragma once

#include "audio/fn/EvaluateDesktopSurfaceAcoustics.hpp"
#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/schema/AtmosphericShockWaveEvent.hpp"
#include "procedural-audio/schema/CompositeProceduralAudioState.hpp"
#include "procedural-audio/schema/ProceduralAudioSceneParameters.hpp"
#include "procedural-audio/schema/SolidImpactEvent.hpp"

#include <SDL3/SDL_audio.h>
#include <array>
#include <atomic>
#include <cstddef>
#include <mutex>

namespace derivean::application::audio {

// RAII SDL3 real-time audio device stream host running the composite procedural physical audio synthesizer (#721)
// with zero dynamic allocations and non-blocking parameter/event transfer on the audio callback thread.
class DesktopAudioEngine final {
  public:
    DesktopAudioEngine() = default;
    ~DesktopAudioEngine();
    DesktopAudioEngine(const DesktopAudioEngine&) = delete;
    DesktopAudioEngine& operator=(const DesktopAudioEngine&) = delete;

    [[nodiscard]] bool initialize() noexcept;
    void shutdown() noexcept;
    void submitFrameUpdate(const EvaluatedDesktopAudioUpdate& update) noexcept;
    void setPaused(bool paused) noexcept;

    [[nodiscard]] bool isActive() const noexcept {
        return audioStream_ != nullptr;
    }

  private:
    static void SDLCALL audioStreamCallback(void* userData, SDL_AudioStream* stream, int additionalAmountBytes,
                                            int totalAmountBytes) noexcept;
    void pullAudioFrames(SDL_AudioStream* stream, int additionalAmountBytes) noexcept;

    static constexpr std::size_t callbackChunkFrameCount = 256U;
    static constexpr std::size_t pendingEventQueueCapacity = 16U;

    SDL_AudioStream* audioStream_ = nullptr;
    bool initializedAudioSubsystem_ = false;
    bool paused_ = false;
    std::atomic<bool> pendingSynthesizerSilence_{false};

    std::mutex bridgeMutex_;
    engine::proceduralAudio::ProceduralAudioSceneParameters stagedParameters_{};
    std::array<engine::proceduralAudio::SolidImpactEvent, pendingEventQueueCapacity> stagedSolidImpacts_{};
    std::size_t stagedSolidImpactCount_ = 0U;
    std::array<engine::proceduralAudio::AtmosphericShockWaveEvent, pendingEventQueueCapacity> stagedShockWaves_{};
    std::size_t stagedShockWaveCount_ = 0U;

    // Owned exclusively by the audio callback thread once stream is active.
    engine::proceduralAudio::CompositeProceduralAudioState synthesizerState_{};
    engine::proceduralAudio::ProceduralAudioSceneParameters activeParameters_{};
    std::array<float, callbackChunkFrameCount * engine::proceduralAudio::audioStereoChannelCount> callbackBuffer_{};
};

} // namespace derivean::application::audio
