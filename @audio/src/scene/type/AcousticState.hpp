#pragma once

#include "codec/type/AudioClip.hpp"
#include "game/type/Frame.hpp"
#include "voxel/type/Grid.hpp"

#include <cstdint>

namespace derivean::audio {

struct ListenerPose {
    Position eye{};
    float yaw{};
    float pitch{};
};

// Command pushed over the lock-free SPSC ring from main thread to audio thread.
struct OneShotCommand {
    SoundId sound{SoundId::Thunder01};
    float gain{0.0f};
    float azimuthRad{0.0f};
    float pitchRatio{1.0f};
    float cutoffHz{18500.0f};
    float speedOfSoundMs{343.0f};
    float attackSec{0.004f};
    bool splashBurst{false};
    bool bigSplash{false};
};

// Pure POD acoustic target state derived each frame from derivean::Frame + ListenerPose.
struct AcousticSnapshot {
    // Sample-backed ambient layers (0..1 target gains)
    float oceanWavesGain{};
    float oceanBeachGain{};
    float oceanCliffGain{};
    float oceanCutoffHz{16000.0f};
    float oceanAzimuthRad{0.0f};
    float oceanBinauralWidth{0.0f};

    float rainLightGain{};
    float rainSteadyGain{};
    float rainHeavyGain{};
    float waterDropsGain{};
    float rainPitch{1.0f};
    float rainCutoffHz{18500.0f};

    float windSampleGain{};
    float windWhistleGain{};
    float windPitch{1.0f};
    float blizzardGain{};
    float blizzardPitch{1.0f};
    float blizzardCutoffHz{18500.0f};

    float streamGain{};
    float underwaterGain{};
    float underwaterRainGain{}; // Nystuen (1986) 14-15 kHz underwater rainfall shimmer

    // Severe storms: Bedard (2005) 3D binaural tornado roar & Hurricane Eyewall / Eye-of-the-Storm rumble
    float tornadoSampleGain{};
    float tornadoPitch{1.0f};
    float tornadoCutoffHz{18500.0f};
    float eyewallRumbleGain{};
    float eyewallCutoffHz{1200.0f};
    float auroraCrackleGain{}; // Laine (2016) Temperature Inversion Layer auroral micro-crackles

    // Dynamic organic modulation envelopes & Minnaert (1933) / van den Doel (2005) bubble rates
    float waveSurgeMod{1.0f};
    float rainSquallMod{1.0f};
    float streamBubbleRate{};
    float dripBubbleRate{};
    float surfBubbleRate{};

    // Procedural aeroacoustics (Kaimal 1972 + Selfridge/Strouhal 2018 + Binaural Tornado)
    float procWindNorm{};
    float procWindMs{};
    float procAglMeters{2.0f};
    float procWindGain{};
    float procHurricane01{};
    float procEnclosure01{};
    float procDustGain{};
    float procTornadoGain{};
    float tornadoAzimuthRad{0.0f};

    // Granular sand avalanche & Song of the Dunes (Douady et al. 2006)
    float sandSlideGain{};
    float duneSongGain{};

    // Canyon & cave acoustic reflections (0 in open plain; physically delayed by 2 * wallDistance / c)
    float reverbWet{};
    float reverbAmbientSend{}; // continuous ambient feed into FDN (0 in open air/valleys; subtle inside roofed caves)
    float reverbWallDistM{220.0f};
    float reverbFeedback{0.48f};
    float reverbDamp{0.45f};
    float speedOfSoundMs{343.0f};

    // Global acoustics (underwater submersion, master gain, pause/mute)
    float surfaceLowpassHz{19500.0f};
    float masterGain{0.85f};
    bool underwater{false};
    bool muted{false};
};

struct PendingThunder {
    double delayRemainingSec{};
    Position sourcePos{};
    double distanceMeters{};
    float intensity{1.0f};
    float pitchRatio{1.0f};
    float cutoffHz{2000.0f};
    SoundId sound{SoundId::Thunder01};
    float attackSec{0.006f};
};

struct AudioStats {
    bool deviceOpen{false};
    bool muted{false};
    bool underwater{false};
    size_t loadedClips{0};
    uint32_t activeOneShots{0};
    uint32_t pendingThunders{0};
    float masterVolume{0.85f};
    float peakLevel{0.0f};
};

} // namespace derivean::audio
