// Cohesive real-time spatial acoustic reverberator (#721/#809): 16-tap directional stereo early-reflection delay line,
// Schroeder (1962) stereo allpass input diffusers, and Jot & Chaigne (1991) 8-channel unitary Walsh-Hadamard Feedback
// Delay Network with cached two-band RT60 damping (316 lines; single owner of SpatialAcousticReverbState).
#include "procedural-audio/fn/ProcessSpatialAcousticReverb.hpp"

#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "surface-acoustics/constant/AcousticPropagationConstants.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::engine::proceduralAudio {
namespace {

constexpr float unitaryHadamardEightScale = 0.35355339059327376f;
constexpr float schroederDiffuserFeedbackGain = 0.62f;
// Mutually prime diffuser lengths at 48 kHz (~3.7 ms, ~8.3 ms left; ~4.3 ms, ~9.7 ms right).
constexpr std::array<std::uint32_t, 2U> leftDiffuserLengthsAtReferenceRate{179U, 397U};
constexpr std::array<std::uint32_t, 2U> rightDiffuserLengthsAtReferenceRate{211U, 467U};

[[nodiscard]] float processSchroederAllpass(std::vector<float>& delayLine, std::uint32_t& index,
                                            float inputSample) noexcept {
    if (delayLine.empty()) {
        return inputSample;
    }
    // Canonical Direct Form II Schroeder (1962) unity-gain allpass: H(z) = (-g + z^-M) / (1 - g z^-M), |H| == 1.
    const float delayedSample = delayLine[index];
    float writeValue = inputSample + schroederDiffuserFeedbackGain * delayedSample;
    if (!std::isfinite(writeValue) || std::abs(writeValue) < 1.0e-18f) {
        writeValue = 0.0f;
    }
    const float outputSample = -schroederDiffuserFeedbackGain * writeValue + delayedSample;
    delayLine[index] = writeValue;
    index = static_cast<std::uint32_t>((static_cast<std::size_t>(index) + 1U) % delayLine.size());
    return outputSample;
}

[[nodiscard]] float readDelayLineLinear(const std::vector<float>& delayLine, std::uint32_t writeIndex,
                                        float delaySamples) noexcept {
    const std::size_t lineLength = delayLine.size();
    if (lineLength < 2U) {
        return 0.0f;
    }
    const float maximumDelay = static_cast<float>(lineLength - 2U);
    const float clampedDelay = std::clamp(delaySamples, 1.0f, maximumDelay);
    const auto integerDelay = static_cast<std::uint32_t>(clampedDelay);
    const float fraction = clampedDelay - static_cast<float>(integerDelay);

    const std::size_t indexZero = (static_cast<std::size_t>(writeIndex) + lineLength - integerDelay) % lineLength;
    const std::size_t indexOne = (indexZero + lineLength - 1U) % lineLength;
    return delayLine[indexZero] + (delayLine[indexOne] - delayLine[indexZero]) * fraction;
}

// Fast orthogonal 8x8 Walsh-Hadamard butterfly (exact energy preservation: sum(y^2) == sum(x^2)).
void applyUnitaryHadamardEight(const std::array<float, feedbackDelayNetworkChannelCount>& input,
                               std::array<float, feedbackDelayNetworkChannelCount>& output) noexcept {
    const float stageOneZero = input[0U] + input[1U];
    const float stageOneOne = input[0U] - input[1U];
    const float stageOneTwo = input[2U] + input[3U];
    const float stageOneThree = input[2U] - input[3U];
    const float stageOneFour = input[4U] + input[5U];
    const float stageOneFive = input[4U] - input[5U];
    const float stageOneSix = input[6U] + input[7U];
    const float stageOneSeven = input[6U] - input[7U];

    const float stageTwoZero = stageOneZero + stageOneTwo;
    const float stageTwoOne = stageOneOne + stageOneThree;
    const float stageTwoTwo = stageOneZero - stageOneTwo;
    const float stageTwoThree = stageOneOne - stageOneThree;
    const float stageTwoFour = stageOneFour + stageOneSix;
    const float stageTwoFive = stageOneFive + stageOneSeven;
    const float stageTwoSix = stageOneFour - stageOneSix;
    const float stageTwoSeven = stageOneFive - stageOneSeven;

    output[0U] = (stageTwoZero + stageTwoFour) * unitaryHadamardEightScale;
    output[1U] = (stageTwoOne + stageTwoFive) * unitaryHadamardEightScale;
    output[2U] = (stageTwoTwo + stageTwoSix) * unitaryHadamardEightScale;
    output[3U] = (stageTwoThree + stageTwoSeven) * unitaryHadamardEightScale;
    output[4U] = (stageTwoZero - stageTwoFour) * unitaryHadamardEightScale;
    output[5U] = (stageTwoOne - stageTwoFive) * unitaryHadamardEightScale;
    output[6U] = (stageTwoTwo - stageTwoSix) * unitaryHadamardEightScale;
    output[7U] = (stageTwoThree - stageTwoSeven) * unitaryHadamardEightScale;
}

} // namespace

void initializeSpatialAcousticReverbState(SpatialAcousticReverbState& state, std::uint32_t sampleRateHertz) {
    const std::uint32_t clampedSampleRate =
        std::clamp(sampleRateHertz, minimumAudioSampleRateHertz, maximumAudioSampleRateHertz);
    state.sampleRateHertz = clampedSampleRate;

    const auto earlyLength = static_cast<std::size_t>(std::ceil(earlyReflectionMaximumDelaySeconds *
                                                                static_cast<double>(clampedSampleRate))) +
                             8U;
    state.earlyLeftDelayLine.assign(earlyLength, 0.0f);
    state.earlyRightDelayLine.assign(earlyLength, 0.0f);
    state.earlyWriteIndex = 0U;

    const auto preDelayLength =
        static_cast<std::size_t>(std::ceil(reverbPreDelayMaximumSeconds * static_cast<double>(clampedSampleRate))) + 8U;
    state.preDelayLeftLine.assign(preDelayLength, 0.0f);
    state.preDelayRightLine.assign(preDelayLength, 0.0f);
    state.preDelayWriteIndex = 0U;

    const double rateScale = static_cast<double>(clampedSampleRate) / static_cast<double>(defaultAudioSampleRateHertz);
    for (std::size_t stageIndex = 0U; stageIndex < 2U; ++stageIndex) {
        const auto leftLength = static_cast<std::size_t>(std::max<std::int64_t>(
            16, static_cast<std::int64_t>(
                    std::llround(static_cast<double>(leftDiffuserLengthsAtReferenceRate[stageIndex]) * rateScale))));
        const auto rightLength = static_cast<std::size_t>(std::max<std::int64_t>(
            16, static_cast<std::int64_t>(
                    std::llround(static_cast<double>(rightDiffuserLengthsAtReferenceRate[stageIndex]) * rateScale))));
        state.leftDiffuserLines[stageIndex].assign(leftLength, 0.0f);
        state.rightDiffuserLines[stageIndex].assign(rightLength, 0.0f);
        state.leftDiffuserIndices[stageIndex] = 0U;
        state.rightDiffuserIndices[stageIndex] = 0U;
    }
    for (std::size_t channelIndex = 0U; channelIndex < feedbackDelayNetworkChannelCount; ++channelIndex) {
        const auto scaledLength = static_cast<std::size_t>(std::max<std::int64_t>(
            64, static_cast<std::int64_t>(std::llround(
                    static_cast<double>(feedbackDelayNetworkPrimeLengthsAtReferenceRate[channelIndex]) * rateScale))));
        state.feedbackDelayLines[channelIndex].assign(scaledLength, 0.0f);
        state.feedbackWriteIndices[channelIndex] = 0U;
        state.channelDampingStates[channelIndex] = 0.0f;
    }

    state.earlyHighFrequencyFilterLeftState = 0.0f;
    state.earlyHighFrequencyFilterRightState = 0.0f;
    state.smoothedLowReverberationSeconds =
        static_cast<float>(surfaceAcoustics::minimumAcousticReverberationTimeSeconds);
    state.smoothedHighReverberationSeconds =
        static_cast<float>(surfaceAcoustics::minimumAcousticReverberationTimeSeconds);
    state.smoothedLateWetGain = 0.0f;
    state.smoothedEarlyWetGain = 0.0f;
    state.cachedLowReverberationSeconds = -1.0f;
    state.cachedHighReverberationSeconds = -1.0f;
    state.coefficientUpdateCountdown = 0U;
    state.initialized = true;
}

void resetSpatialAcousticReverbDelayLines(SpatialAcousticReverbState& state) noexcept {
    std::fill(state.earlyLeftDelayLine.begin(), state.earlyLeftDelayLine.end(), 0.0f);
    std::fill(state.earlyRightDelayLine.begin(), state.earlyRightDelayLine.end(), 0.0f);
    std::fill(state.preDelayLeftLine.begin(), state.preDelayLeftLine.end(), 0.0f);
    std::fill(state.preDelayRightLine.begin(), state.preDelayRightLine.end(), 0.0f);
    for (std::size_t stageIndex = 0U; stageIndex < 2U; ++stageIndex) {
        std::fill(state.leftDiffuserLines[stageIndex].begin(), state.leftDiffuserLines[stageIndex].end(), 0.0f);
        std::fill(state.rightDiffuserLines[stageIndex].begin(), state.rightDiffuserLines[stageIndex].end(), 0.0f);
        state.leftDiffuserIndices[stageIndex] = 0U;
        state.rightDiffuserIndices[stageIndex] = 0U;
    }
    for (std::size_t channelIndex = 0U; channelIndex < feedbackDelayNetworkChannelCount; ++channelIndex) {
        std::fill(state.feedbackDelayLines[channelIndex].begin(), state.feedbackDelayLines[channelIndex].end(), 0.0f);
        state.feedbackWriteIndices[channelIndex] = 0U;
        state.channelDampingStates[channelIndex] = 0.0f;
    }
    state.earlyWriteIndex = 0U;
    state.preDelayWriteIndex = 0U;
    state.earlyHighFrequencyFilterLeftState = 0.0f;
    state.earlyHighFrequencyFilterRightState = 0.0f;
}

StereoAudioSample processSpatialAcousticReverbSample(
    SpatialAcousticReverbState& state, StereoAudioSample dryInput,
    const surfaceAcoustics::AcousticEnvironmentSnapshot& environment) noexcept {
    if (!state.initialized || state.earlyLeftDelayLine.empty()) {
        return dryInput;
    }
    const float sampleRateFloat = static_cast<float>(state.sampleRateHertz);
    const float smoothAlpha = 1.0f - std::exp(-1.0f / (0.06f * sampleRateFloat));

    const float targetLowTime = static_cast<float>(std::clamp(
        environment.lowFrequencyReverberationTimeSeconds, surfaceAcoustics::minimumAcousticReverberationTimeSeconds,
        surfaceAcoustics::maximumAcousticReverberationTimeSeconds));
    const float targetHighTime = static_cast<float>(std::clamp(
        std::min(environment.highFrequencyReverberationTimeSeconds, environment.lowFrequencyReverberationTimeSeconds),
        surfaceAcoustics::minimumAcousticReverberationTimeSeconds, static_cast<double>(targetLowTime)));
    const float targetLateWet = static_cast<float>(std::clamp(environment.lateReverbWetGain, 0.0, 0.88));
    const float targetEarlyWet = static_cast<float>(
        std::clamp(environment.earlyReflectionEnergyGain * environment.atmosphericAcousticTransmissionGain, 0.0, 0.85));

    state.smoothedLowReverberationSeconds += (targetLowTime - state.smoothedLowReverberationSeconds) * smoothAlpha;
    state.smoothedHighReverberationSeconds += (targetHighTime - state.smoothedHighReverberationSeconds) * smoothAlpha;
    state.smoothedLateWetGain += (targetLateWet - state.smoothedLateWetGain) * smoothAlpha;
    state.smoothedEarlyWetGain += (targetEarlyWet - state.smoothedEarlyWetGain) * smoothAlpha;

    // 1. Directional early-reflection tapped stereo delay line from #809 3D SDF reflection taps.
    const std::size_t earlyLineSize = state.earlyLeftDelayLine.size();
    state.earlyLeftDelayLine[state.earlyWriteIndex] = dryInput.left;
    state.earlyRightDelayLine[state.earlyWriteIndex] = dryInput.right;

    float earlyLeftSum = 0.0f;
    float earlyRightSum = 0.0f;
    const std::size_t tapCount = std::min<std::size_t>(environment.activeEarlyReflectionCount,
                                                       surfaceAcoustics::maximumAcousticEarlyReflectionTaps);
    if (tapCount > 0U && state.smoothedEarlyWetGain > 1.0e-5f) {
        const float earlyEnvelopeScale =
            targetEarlyWet > 1.0e-4f ? std::clamp(state.smoothedEarlyWetGain / targetEarlyWet, 0.0f, 1.25f) : 1.0f;
        const float tapNormalization = (0.48f * earlyEnvelopeScale) / std::sqrt(static_cast<float>(tapCount));
        for (std::size_t tapIndex = 0U; tapIndex < tapCount; ++tapIndex) {
            const auto& tap = environment.earlyReflections[tapIndex];
            if (!tap.valid || !(tap.delaySeconds > 0.0)) {
                continue;
            }
            const float delaySamples = static_cast<float>(tap.delaySeconds) * sampleRateFloat;
            const float delayedMono =
                0.5f * (readDelayLineLinear(state.earlyLeftDelayLine, state.earlyWriteIndex, delaySamples) +
                        readDelayLineLinear(state.earlyRightDelayLine, state.earlyWriteIndex, delaySamples));
            const auto [panLeft, panRight] = computeConstantPowerStereoGains(tap.stereoPan);
            const float tapGain =
                static_cast<float>(0.5 * (tap.lowFrequencyGain + tap.highFrequencyGain)) * tapNormalization;
            earlyLeftSum += delayedMono * tapGain * panLeft;
            earlyRightSum += delayedMono * tapGain * panRight;
        }
    }
    state.earlyWriteIndex =
        static_cast<std::uint32_t>((static_cast<std::size_t>(state.earlyWriteIndex) + 1U) % earlyLineSize);

    // Subtle high-frequency air/wall warmth on early reflections.
    const float earlyFilterAlpha = 0.58f;
    state.earlyHighFrequencyFilterLeftState +=
        (earlyLeftSum - state.earlyHighFrequencyFilterLeftState) * earlyFilterAlpha;
    state.earlyHighFrequencyFilterRightState +=
        (earlyRightSum - state.earlyHighFrequencyFilterRightState) * earlyFilterAlpha;

    // 2. Pre-delay into Jot & Chaigne (1991) 8-channel unitary Hadamard Feedback Delay Network.
    const std::size_t preDelaySize = state.preDelayLeftLine.size();
    state.preDelayLeftLine[state.preDelayWriteIndex] = dryInput.left + earlyLeftSum * 0.35f;
    state.preDelayRightLine[state.preDelayWriteIndex] = dryInput.right + earlyRightSum * 0.35f;
    const float preDelaySamples =
        static_cast<float>(std::clamp(environment.preDelaySeconds, 0.002, reverbPreDelayMaximumSeconds - 0.005)) *
        sampleRateFloat;
    float diffusedLeft = readDelayLineLinear(state.preDelayLeftLine, state.preDelayWriteIndex, preDelaySamples);
    float diffusedRight = readDelayLineLinear(state.preDelayRightLine, state.preDelayWriteIndex, preDelaySamples);
    state.preDelayWriteIndex =
        static_cast<std::uint32_t>((static_cast<std::size_t>(state.preDelayWriteIndex) + 1U) % preDelaySize);
    for (std::size_t stageIndex = 0U; stageIndex < 2U; ++stageIndex) {
        diffusedLeft = processSchroederAllpass(state.leftDiffuserLines[stageIndex],
                                               state.leftDiffuserIndices[stageIndex], diffusedLeft);
        diffusedRight = processSchroederAllpass(state.rightDiffuserLines[stageIndex],
                                                state.rightDiffuserIndices[stageIndex], diffusedRight);
    }

    // Refresh Jot & Chaigne (1991) delay-proportional DC and Nyquist RT60 damping coefficients at control rate
    // (every 64 samples when RT60 drifts > 1e-4 s), avoiding 768k powf/s in steady-state playback.
    if (state.coefficientUpdateCountdown == 0U) {
        state.coefficientUpdateCountdown = 64U;
        if (std::abs(state.smoothedLowReverberationSeconds - state.cachedLowReverberationSeconds) > 1.0e-4f ||
            std::abs(state.smoothedHighReverberationSeconds - state.cachedHighReverberationSeconds) > 1.0e-4f) {
            state.cachedLowReverberationSeconds = state.smoothedLowReverberationSeconds;
            state.cachedHighReverberationSeconds = state.smoothedHighReverberationSeconds;
            const float inverseLowTime = 1.0f / std::max(state.smoothedLowReverberationSeconds, 0.03f);
            const float inverseHighTime = 1.0f / std::max(state.smoothedHighReverberationSeconds, 0.03f);
            for (std::size_t channelIndex = 0U; channelIndex < feedbackDelayNetworkChannelCount; ++channelIndex) {
                const float delaySeconds =
                    static_cast<float>(state.feedbackDelayLines[channelIndex].size()) / sampleRateFloat;
                const float directCurrentGain =
                    std::clamp(std::pow(10.0f, -3.0f * delaySeconds * inverseLowTime), 0.0f, 0.996f);
                const float nyquistGain =
                    std::clamp(std::pow(10.0f, -3.0f * delaySeconds * inverseHighTime), 0.0f, directCurrentGain);
                const float gainRatio =
                    directCurrentGain > 1.0e-5f ? std::clamp(nyquistGain / directCurrentGain, 0.05f, 1.0f) : 1.0f;
                state.cachedDirectCurrentGains[channelIndex] = directCurrentGain;
                state.cachedLowpassPoles[channelIndex] = (1.0f - gainRatio) / (1.0f + gainRatio);
            }
        }
    }
    --state.coefficientUpdateCountdown;

    std::array<float, feedbackDelayNetworkChannelCount> dampedOutputs{};
    for (std::size_t channelIndex = 0U; channelIndex < feedbackDelayNetworkChannelCount; ++channelIndex) {
        const auto& delayLine = state.feedbackDelayLines[channelIndex];
        const std::uint32_t readIndex = state.feedbackWriteIndices[channelIndex];
        const float delayedSample = delayLine[readIndex];
        const float directCurrentGain = state.cachedDirectCurrentGains[channelIndex];
        const float lowpassPole = state.cachedLowpassPoles[channelIndex];

        float filtered = (1.0f - lowpassPole) * (directCurrentGain * delayedSample) +
                         lowpassPole * state.channelDampingStates[channelIndex];
        if (std::abs(filtered) < 1.0e-18f) {
            filtered = 0.0f;
        }
        state.channelDampingStates[channelIndex] = filtered;
        dampedOutputs[channelIndex] = filtered;
    }

    std::array<float, feedbackDelayNetworkChannelCount> mixedFeedback{};
    applyUnitaryHadamardEight(dampedOutputs, mixedFeedback);

    constexpr std::array<float, feedbackDelayNetworkChannelCount> inputInjectionSigns{
        1.0f, -1.0f, 1.0f, -1.0f, 1.0f, -1.0f, 1.0f, -1.0f,
    };
    const float inputScale = 0.35355339f;
    for (std::size_t channelIndex = 0U; channelIndex < feedbackDelayNetworkChannelCount; ++channelIndex) {
        const float stereoSource = (channelIndex & 1U) == 0U ? diffusedLeft : diffusedRight;
        auto& delayLine = state.feedbackDelayLines[channelIndex];
        const std::uint32_t writeIndex = state.feedbackWriteIndices[channelIndex];
        delayLine[writeIndex] =
            mixedFeedback[channelIndex] + stereoSource * inputInjectionSigns[channelIndex] * inputScale;
        state.feedbackWriteIndices[channelIndex] =
            static_cast<std::uint32_t>((static_cast<std::size_t>(writeIndex) + 1U) % delayLine.size());
    }

    // Decorrelated stereo tap summation across alternating Hadamard channels.
    const float lateLeft = (dampedOutputs[0U] - dampedOutputs[2U] + dampedOutputs[4U] - dampedOutputs[6U]) * 0.50f;
    const float lateRight = (dampedOutputs[1U] - dampedOutputs[3U] + dampedOutputs[5U] - dampedOutputs[7U]) * 0.50f;

    return StereoAudioSample{
        .left = dryInput.left + state.earlyHighFrequencyFilterLeftState * 0.85f + lateLeft * state.smoothedLateWetGain,
        .right =
            dryInput.right + state.earlyHighFrequencyFilterRightState * 0.85f + lateRight * state.smoothedLateWetGain,
    };
}

} // namespace derivean::engine::proceduralAudio
