#include "audio/service/DesktopAudioEngine.hpp"

#include "procedural-audio/fn/RenderCompositeProceduralAudio.hpp"

#include <SDL3/SDL_init.h>
#include <algorithm>
#include <cstdio>

namespace derivean::application::audio {

DesktopAudioEngine::~DesktopAudioEngine() {
    shutdown();
}

bool DesktopAudioEngine::initialize() noexcept {
    if (audioStream_ != nullptr) {
        return true;
    }
    if (!SDL_WasInit(SDL_INIT_AUDIO)) {
        if (!SDL_InitSubSystem(SDL_INIT_AUDIO)) {
            std::fprintf(stderr, "[audio] SDL audio subsystem unavailable (continuing muted): %s\n", SDL_GetError());
            return false;
        }
        initializedAudioSubsystem_ = true;
    }

    try {
        engine::proceduralAudio::initializeCompositeProceduralAudioState(
            synthesizerState_, engine::proceduralAudio::defaultAudioSampleRateHertz);
    } catch (...) {
        shutdown();
        return false;
    }

    stagedParameters_.masterVolumeGain = 0.0;
    activeParameters_.masterVolumeGain = 0.0;
    stagedSolidImpactCount_ = 0U;
    stagedShockWaveCount_ = 0U;
    pendingSynthesizerSilence_.store(false, std::memory_order_relaxed);

    const SDL_AudioSpec audioSpecification{
        .format = SDL_AUDIO_F32,
        .channels = static_cast<int>(engine::proceduralAudio::audioStereoChannelCount),
        .freq = static_cast<int>(engine::proceduralAudio::defaultAudioSampleRateHertz),
    };
    audioStream_ = SDL_OpenAudioDeviceStream(SDL_AUDIO_DEVICE_DEFAULT_PLAYBACK, &audioSpecification,
                                             &DesktopAudioEngine::audioStreamCallback, this);
    if (audioStream_ == nullptr) {
        std::fprintf(stderr, "[audio] Could not open playback audio device (continuing muted): %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    if (!SDL_ResumeAudioStreamDevice(audioStream_)) {
        std::fprintf(stderr, "[audio] Could not start playback audio device (continuing muted): %s\n", SDL_GetError());
        shutdown();
        return false;
    }
    paused_ = false;
    return true;
}

void DesktopAudioEngine::shutdown() noexcept {
    if (audioStream_ != nullptr) {
        SDL_DestroyAudioStream(audioStream_);
        audioStream_ = nullptr;
    }
    if (initializedAudioSubsystem_) {
        SDL_QuitSubSystem(SDL_INIT_AUDIO);
        initializedAudioSubsystem_ = false;
    }
    paused_ = false;
}

void DesktopAudioEngine::submitFrameUpdate(const EvaluatedDesktopAudioUpdate& update) noexcept {
    if (audioStream_ == nullptr) {
        return;
    }
    std::lock_guard<std::mutex> lockGuard(bridgeMutex_);
    stagedParameters_ = update.sceneParameters;
    for (std::size_t impactIndex = 0U; impactIndex < update.solidImpactCount; ++impactIndex) {
        if (stagedSolidImpactCount_ < pendingEventQueueCapacity) {
            stagedSolidImpacts_[stagedSolidImpactCount_++] = update.solidImpacts[impactIndex];
        }
    }
    for (std::size_t shockIndex = 0U; shockIndex < update.shockWaveCount; ++shockIndex) {
        if (stagedShockWaveCount_ < pendingEventQueueCapacity) {
            stagedShockWaves_[stagedShockWaveCount_++] = update.shockWaves[shockIndex];
        }
    }
}

void DesktopAudioEngine::setPaused(bool paused) noexcept {
    if (audioStream_ == nullptr || paused_ == paused) {
        return;
    }
    paused_ = paused;
    if (paused_) {
        {
            std::lock_guard<std::mutex> lockGuard(bridgeMutex_);
            stagedParameters_.masterVolumeGain = 0.0;
            stagedSolidImpactCount_ = 0U;
            stagedShockWaveCount_ = 0U;
        }
        pendingSynthesizerSilence_.store(true, std::memory_order_release);
        static_cast<void>(SDL_PauseAudioStreamDevice(audioStream_));
        static_cast<void>(SDL_ClearAudioStream(audioStream_));
    } else {
        static_cast<void>(SDL_ResumeAudioStreamDevice(audioStream_));
    }
}

void SDLCALL DesktopAudioEngine::audioStreamCallback(void* userData, SDL_AudioStream* stream, int additionalAmountBytes,
                                                     int /*totalAmountBytes*/) noexcept {
    auto* self = static_cast<DesktopAudioEngine*>(userData);
    if (self != nullptr && stream != nullptr && additionalAmountBytes > 0) {
        self->pullAudioFrames(stream, additionalAmountBytes);
    }
}

void DesktopAudioEngine::pullAudioFrames(SDL_AudioStream* stream, int additionalAmountBytes) noexcept {
    if (pendingSynthesizerSilence_.exchange(false, std::memory_order_acq_rel)) {
        engine::proceduralAudio::silenceCompositeProceduralAudioState(synthesizerState_);
        activeParameters_.masterVolumeGain = 0.0;
    }
    // Non-blocking try_to_lock keeps the real-time audio callback jitter-free even during frame updates.
    if (std::unique_lock<std::mutex> tryLock(bridgeMutex_, std::try_to_lock); tryLock.owns_lock()) {
        activeParameters_ = stagedParameters_;
        for (std::size_t impactIndex = 0U; impactIndex < stagedSolidImpactCount_; ++impactIndex) {
            engine::proceduralAudio::triggerCompositeSolidImpactEvent(
                synthesizerState_, stagedSolidImpacts_[impactIndex], activeParameters_.atmosphericPressureScale);
        }
        stagedSolidImpactCount_ = 0U;
        for (std::size_t shockIndex = 0U; shockIndex < stagedShockWaveCount_; ++shockIndex) {
            engine::proceduralAudio::triggerCompositeAtmosphericShockWaveEvent(synthesizerState_,
                                                                               stagedShockWaves_[shockIndex]);
        }
        stagedShockWaveCount_ = 0U;
    }

    constexpr int bytesPerStereoFrame =
        static_cast<int>(engine::proceduralAudio::audioStereoChannelCount * sizeof(float));
    int remainingFrames = (additionalAmountBytes + bytesPerStereoFrame - 1) / bytesPerStereoFrame;
    while (remainingFrames > 0) {
        const std::size_t chunkFrames =
            std::min<std::size_t>(static_cast<std::size_t>(remainingFrames), callbackChunkFrameCount);
        engine::proceduralAudio::renderCompositeProceduralAudioBlock(synthesizerState_, activeParameters_,
                                                                     callbackBuffer_, chunkFrames);
        const int chunkBytes = static_cast<int>(chunkFrames) * bytesPerStereoFrame;
        if (!SDL_PutAudioStreamData(stream, callbackBuffer_.data(), chunkBytes)) {
            break;
        }
        remainingFrames -= static_cast<int>(chunkFrames);
    }
}

} // namespace derivean::application::audio
