#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <vector>

namespace derivean::audio {

inline constexpr uint32_t AudioSampleRate = 48000;

enum class SoundId : uint8_t {
    Thunder01 = 0,
    Thunder02,
    Thunder03,
    Thunder04,
    Thunder05,
    Thunder06,
    Thunder07,
    Thunder08,
    RainLight,
    RainSteady,
    RainHeavy,
    WaterDrops,
    OceanWaves,
    OceanBeach,
    OceanCliff,
    Underwater,
    SplashBig,
    SplashSmall,
    Stream,
    WindBase,
    WindWhistle,
    StepRock01,
    StepRock02,
    StepRock03,
    StepRock04,
    StepDirt01,
    StepDirt02,
    StepDirt03,
    StepDirt04,
    StepSnow01,
    StepSnow02,
    StepSnow03,
    StepSnow04,
    DigRock01,
    DigRock02,
    DigRock03,
    DigDirt01,
    DigDirt02,
    DigDirt03,
    PlaceRock,
    CollapseRock01,
    CollapseRock02,
    StormRumble,
    Blizzard,
    IceCrack01,
    IceCrack02,
    IceCrack03,
    Count,
};

inline constexpr size_t SoundCount = static_cast<size_t>(SoundId::Count);

inline constexpr std::array<std::string_view, SoundCount> SoundResourceKeys = {
    "sfx/thunder_01.opus",
    "sfx/thunder_02.opus",
    "sfx/thunder_03.opus",
    "sfx/thunder_04.opus",
    "sfx/thunder_05.opus",
    "sfx/thunder_06.opus",
    "sfx/thunder_07.opus",
    "sfx/thunder_08.opus",
    "sfx/rain_light.opus",
    "sfx/rain_steady.opus",
    "sfx/rain_heavy.opus",
    "sfx/water_drops.opus",
    "sfx/ocean_waves.opus",
    "sfx/ocean_beach.opus",
    "sfx/ocean_cliff.opus",
    "sfx/underwater.opus",
    "sfx/splash_big.opus",
    "sfx/splash_small.opus",
    "sfx/stream.opus",
    "sfx/wind_base.opus",
    "sfx/wind_whistle.opus",
    "sfx/step_rock_01.opus",
    "sfx/step_rock_02.opus",
    "sfx/step_rock_03.opus",
    "sfx/step_rock_04.opus",
    "sfx/step_dirt_01.opus",
    "sfx/step_dirt_02.opus",
    "sfx/step_dirt_03.opus",
    "sfx/step_dirt_04.opus",
    "sfx/step_snow_01.opus",
    "sfx/step_snow_02.opus",
    "sfx/step_snow_03.opus",
    "sfx/step_snow_04.opus",
    "sfx/dig_rock_01.opus",
    "sfx/dig_rock_02.opus",
    "sfx/dig_rock_03.opus",
    "sfx/dig_dirt_01.opus",
    "sfx/dig_dirt_02.opus",
    "sfx/dig_dirt_03.opus",
    "sfx/place_rock.opus",
    "sfx/collapse_rock_01.opus",
    "sfx/collapse_rock_02.opus",
    "sfx/storm_rumble.opus",
    "sfx/blizzard.opus",
    "sfx/ice_crack_01.opus",
    "sfx/ice_crack_02.opus",
    "sfx/ice_crack_03.opus",
};

// Decoded 48 kHz 16-bit signed PCM clip (compact cache-friendly RAM footprint; zero audio-thread I/O).
struct AudioClip {
    std::vector<int16_t> samples;
    uint32_t sampleRate{AudioSampleRate};
    uint32_t channels{1};

    [[nodiscard]] size_t frameCount() const noexcept {
        return channels > 0 ? samples.size() / channels : 0;
    }

    [[nodiscard]] double durationSec() const noexcept {
        return sampleRate > 0 ? double(frameCount()) / double(sampleRate) : 0.0;
    }

    [[nodiscard]] bool empty() const noexcept { return frameCount() == 0; }

    [[nodiscard]] inline float sampleLinear(double framePos, uint32_t ch, bool wrap) const noexcept {
        const size_t n = frameCount();
        if (n == 0 || !std::isfinite(framePos)) return 0.0f;
        const uint32_t c = ch < channels ? ch : 0;
        if (wrap) {
            framePos -= std::floor(framePos / double(n)) * double(n);
            if (framePos < 0.0) framePos += double(n);
            if (framePos >= double(n)) framePos = 0.0;
        } else if (framePos < 0.0 || framePos >= double(n)) {
            return 0.0f;
        }
        size_t i0 = static_cast<size_t>(framePos);
        if (i0 >= n) i0 = wrap ? 0 : (n - 1);
        const float frac = std::clamp(static_cast<float>(framePos - double(i0)), 0.0f, 1.0f);
        const size_t i1 = wrap ? ((i0 + 1) % n) : (i0 + 1 < n ? i0 + 1 : i0);
        constexpr float invScale = 1.0f / 32768.0f;
        const float s0 = float(samples[i0 * channels + c]) * invScale;
        const float s1 = float(samples[i1 * channels + c]) * invScale;
        return s0 + (s1 - s0) * frac;
    }
};

struct SampleBank {
    std::array<AudioClip, SoundCount> clips{};
    size_t loadedCount{};

    [[nodiscard]] const AudioClip& get(SoundId id) const noexcept {
        const size_t idx = static_cast<size_t>(id);
        if (idx >= SoundCount) {
            static const AudioClip kEmpty{};
            return kEmpty;
        }
        return clips[idx];
    }
};

} // namespace derivean::audio
