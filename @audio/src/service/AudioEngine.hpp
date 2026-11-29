#pragma once

#include "codec/type/AudioClip.hpp"
#include "dsp/type/BinauralPanner.hpp"
#include "dsp/type/CanyonReverb.hpp"
#include "dsp/type/GranularAcoustics.hpp"
#include "dsp/type/LiquidPhysics.hpp"
#include "dsp/type/ModalFoley.hpp"
#include "dsp/type/NoiseOsc.hpp"
#include "dsp/type/SvfFilter.hpp"
#include "dsp/type/Voices.hpp"
#include "game/type/Frame.hpp"
#include "scene/type/AcousticState.hpp"

#include <SDL3/SDL_audio.h>

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::audio {

// Real-time physical & procedural audio engine backed by SDL3 audio + embedded CC0 Opus clips.
// Lock-free audio thread: uses a 3-slot triple buffer for AcousticSnapshot and an SPSC ring
// for one-shot events (thunderclaps, splashes), with zero allocations or mutexes in the callback.
class AudioEngine {
public:
    AudioEngine() = default;
    ~AudioEngine() { destroy(); }

    AudioEngine(const AudioEngine&) = delete;
    AudioEngine& operator=(const AudioEngine&) = delete;

    // Loads embedded Opus sample bank and optionally opens the default SDL3 playback stream.
    // Returns true if the sample bank loaded cleanly (audio device failure is non-fatal).
    bool init(bool openDevice = true);
    void resetWorld();
    void destroy();

    // Advances physical sound scheduling and publishes updated acoustic state from the game frame.
    void update(const derivean::Frame* frame, const ListenerPose& listener, float dt, bool paused);

    // Schedules an authoritative 3D lightning discharge (multi-segment traveling thunder).
    void triggerLightning(const derivean::LightningBolt& bolt);

    // Schedules a 3D water splash event immediately.
    void triggerSplash(const Position& pos, float energy01, bool big);

    // Schedules a physically-based FoleyAutomatic modal impact (van den Doel et al. 2001).
    void triggerFoley(const Position& pos, Material material, float energy01, float sizeScale);

    void setMasterVolume(float volume01) noexcept;
    void setMuted(bool muted) noexcept;
    [[nodiscard]] bool isMuted() const noexcept { return muted_; }
    [[nodiscard]] float masterVolume() const noexcept { return masterVolume_; }
    [[nodiscard]] AudioStats stats() const noexcept;

    // Deterministic DSP render entry point (used both by the SDL3 audio callback and headless unit tests).
    void renderBlock(float* interleavedStereo, size_t frames) noexcept;

private:
    static void SDLCALL sdlAudioCallback(void* userdata, SDL_AudioStream* stream,
                                         int additionalAmount, int totalAmount);

    bool pushOneShot(const OneShotCommand& cmd) noexcept;
    bool popOneShot(OneShotCommand& out) noexcept;
    bool pushFoley(const FoleyCommand& cmd) noexcept;
    bool popFoley(FoleyCommand& out) noexcept;
    void publishSnapshot(const AcousticSnapshot& snap) noexcept;
    const AcousticSnapshot& acquireSnapshot() noexcept;

    static constexpr size_t LoopCount = 11;
    static constexpr size_t MaxOneShots = 24;
    static constexpr size_t RingCapacity = 64;
    static constexpr size_t FoleyRingCapacity = 32;

    SampleBank bank_{};
    SDL_AudioStream* stream_{nullptr};
    bool initialized_{false};
    bool deviceOpen_{false};

    // Triple-buffered AcousticSnapshot (wait-free, tear-free main -> audio exchange;
    // bits 0..1 hold slot index in {0,1,2}, bit 2 (0x04) marks a newly published snapshot).
    std::array<AcousticSnapshot, 3> snapshots_{};
    std::atomic<uint8_t> publishedSlot_{0};
    uint8_t writeSlot_{1};
    uint8_t readSlot_{2};

    // Lock-free SPSC ring buffers for spatial one-shot events and modal foley impacts.
    std::array<OneShotCommand, RingCapacity> ring_{};
    std::atomic<uint32_t> ringHead_{0};
    std::atomic<uint32_t> ringTail_{0};

    std::array<FoleyCommand, FoleyRingCapacity> foleyRing_{};
    std::atomic<uint32_t> foleyHead_{0};
    std::atomic<uint32_t> foleyTail_{0};

    // Audio-thread DSP state (touched exclusively inside renderBlock / callback after init).
    std::array<DualPlayheadLoop, LoopCount> loops_{};
    std::array<OneShotVoice, MaxOneShots> oneShots_{};
    ProceduralAtmosphere procAtmo_{};
    LiquidPhysics liquid_{};
    ModalFoleyBank foley_{};
    GranularAcoustics granular_{};
    BinauralHead oceanHead_{};
    CanyonReverb canyonReverb_{};
    StereoSvf surfaceFilter1_{};
    StereoSvf surfaceFilter2_{};
    float smoothSurfaceCutoff_{19500.0f};
    float smoothMasterGain_{0.0f};
    std::atomic<uint32_t> resetGen_{0};
    uint32_t seenResetGen_{0};
    std::atomic<uint32_t> activeOneShotCount_{0};
    std::atomic<float> lastPeak_{0.0f};

    // Main-thread scheduling state.
    std::vector<PendingThunder> pendingThunders_{};
    ListenerPose lastListener_{};
    double lastTempC_{15.0};
    double lastHumidity_{0.55};
    double lastPressurePa_{101325.0};
    double lastImpulseTime_{-1.0};
    float footstepAccum_{0.0f};
    bool footstepRight_{false};
    uint32_t rngState_{0xDEADBEEFu};
    float masterVolume_{0.85f};
    bool muted_{false};
    bool lastUnderwater_{false};
};

} // namespace derivean::audio
