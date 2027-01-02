// Cohesive procedural modal solid impact and dual-phase stride footstep synthesizer (#721): elastic wave-speed
// modal bank, Hertzian contact transient, granular shear scuff, Minnaert wet-splash excitation, and voice stepping
// (322 lines; single owner of the ModalImpactAndFootstepState voice pool).
#include "procedural-audio/fn/SynthesizeModalImpactsAndSteps.hpp"

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "procedural-audio/fn/SynthesizeTurbulentFluid.hpp"
#include "surface-acoustics/fn/EvaluateAcousticSurfaceProperties.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::engine::proceduralAudio {
namespace {

// Inharmonic flexural/compressional solid mode frequency ratios (inspired by irregular elastic solid modal spectra;
// van den Doel, Kry & Pai 2001) ensuring natural non-musical stone/clast timbre rather than harmonic bell ringing.
constexpr std::array<double, maximumModalResonatorsPerImpact> elasticModalFrequencyRatios{
    1.000, 1.418, 2.093, 2.861, 3.742, 4.917, 6.285, 7.934,
};

constexpr std::array<double, maximumModalResonatorsPerImpact> elasticModalRelativeAmplitudes{
    1.00, 0.78, 0.62, 0.48, 0.36, 0.25, 0.17, 0.11,
};

[[nodiscard]] double computeSolidCharacteristicWaveSpeedMetersPerSecond(double densityKilogramsPerCubicMeter,
                                                                        double yieldStrengthPascals,
                                                                        double porosityFraction) noexcept {
    const double safeDensity = std::clamp(densityKilogramsPerCubicMeter, 250.0, 9'000.0);
    const double safeYieldStrength = std::clamp(yieldStrengthPascals, 1.0e4, 1.0e9);
    const double safePorosity = std::clamp(porosityFraction, 0.0, 0.95);
    // Elastic modulus scales broadly with yield strength (~150x for brittle/granular media) and decays with porosity.
    const double effectiveModulusPascals = safeYieldStrength * 160.0 * std::pow(1.0 - 0.88 * safePorosity, 1.8);
    return std::clamp(std::sqrt(effectiveModulusPascals / safeDensity), 65.0, 6'200.0);
}

[[nodiscard]] SolidImpactEvent buildSubstrateStepEvent(const ProceduralAudioSceneParameters& parameters,
                                                       double strideSpeedMetersPerSecond, double impulseScale,
                                                       double stereoPan, std::uint64_t eventSeed) noexcept {
    const double clampedSpeed = std::clamp(strideSpeedMetersPerSecond, 0.4, 10.0);
    const double speedIntensity = std::clamp(clampedSpeed / 4.8, 0.45, 1.85);
    return SolidImpactEvent{
        .impactImpulseNewtonSeconds = 11.0 * speedIntensity * impulseScale,
        .objectMassKilograms = 4.2,
        .objectRadiusMeters = 0.19,
        .densityKilogramsPerCubicMeter = parameters.substrateDensityKilogramsPerCubicMeter,
        .yieldStrengthPascals = parameters.substrateYieldStrengthPascals,
        .porosityFraction = parameters.substratePorosityFraction,
        .moistureFraction = parameters.substrateMoistureFraction,
        .shallowFluidDepthMeters = parameters.substrateShallowFluidDepthMeters,
        .distanceMeters = 1.65,
        .stereoPan = stereoPan,
        .dopplerPitchRatio = 1.0,
        .isFootstepContact = true,
        .eventSeed = eventSeed,
    };
}

} // namespace

void initializeModalImpactAndFootstepState(ModalImpactAndFootstepState& state, std::uint64_t seed) noexcept {
    state = {};
    // Pre-bias stride accumulator so the first footstep sounds responsively shortly after starting to walk.
    state.strideDistanceAccumulatorMeters = nominalStrideLengthMeters * 0.38;
    state.stepSequenceCounter = seed == 0U ? 1U : seed;
}

void triggerModalSolidImpact(ModalImpactAndFootstepState& state, TurbulentFluidState* optionalFluidState,
                             const SolidImpactEvent& event, double atmosphericPressureScale,
                             float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const double atmosphericGain =
        surfaceAcoustics::computeAtmosphericAcousticTransmissionGain(atmosphericPressureScale);
    if (atmosphericGain <= 1.0e-5 || !(event.impactImpulseNewtonSeconds > 0.0)) {
        return;
    }

    // Choose inactive voice slot or steal voice with smallest remaining lifetime.
    std::size_t chosenSlot = 0U;
    float minimumRemaining = 1.0e9f;
    for (std::size_t voiceIndex = 0U; voiceIndex < state.impactVoices.size(); ++voiceIndex) {
        if (!state.impactVoices[voiceIndex].active) {
            chosenSlot = voiceIndex;
            break;
        }
        if (state.impactVoices[voiceIndex].remainingSeconds < minimumRemaining) {
            minimumRemaining = state.impactVoices[voiceIndex].remainingSeconds;
            chosenSlot = voiceIndex;
        }
    }

    ModalImpactVoice& voice = state.impactVoices[chosenSlot];
    voice = {};
    voice.voiceNoise.randomState = event.eventSeed * 0x9E3779B97F4A7C15ULL + 0x517CC1B727220A95ULL;

    const double porosity = std::clamp(event.porosityFraction, 0.0, 0.95);
    const double moisture = std::clamp(event.moistureFraction, 0.0, 1.0);
    const double stiffnessIndex =
        std::clamp((std::log10(std::clamp(event.yieldStrengthPascals, 1.0e4, 1.0e9)) - 4.0) / 5.0, 0.0, 1.0);
    const double compactnessIndex = std::clamp((1.0 - porosity) * (0.45 + 0.55 * stiffnessIndex), 0.0, 1.0);
    const double waveSpeedMetersPerSecond = computeSolidCharacteristicWaveSpeedMetersPerSecond(
        event.densityKilogramsPerCubicMeter, event.yieldStrengthPascals, porosity);
    const double safeRadiusMeters = std::clamp(event.objectRadiusMeters, 0.03, 6.0);
    const double safeDoppler = std::clamp(event.dopplerPitchRatio, 0.25, 4.0);
    const double distanceMeters = std::max(event.distanceMeters, 0.35);

    const double highAirAbsorption = surfaceAcoustics::computeAtmosphericIntensityAbsorptionPerMeter(
        surfaceAcoustics::atmosphericIntensityAbsorptionHighFrequencyPerMeter, atmosphericPressureScale);
    const double airHighTransmission =
        surfaceAcoustics::computeAirAmplitudeTransmission(distanceMeters, highAirAbsorption);

    const double distanceGain = 2.0 / (2.0 + distanceMeters);
    const double impulseEnergyGain =
        std::clamp(std::sqrt(event.impactImpulseNewtonSeconds / 22.0), 0.06, 1.35) * distanceGain * atmosphericGain;
    const auto [leftPanGain, rightPanGain] = computeConstantPowerStereoGains(event.stereoPan);

    // Fundamental frequency scales inversely with object radius and proportionally to elastic wave speed.
    const double pitchJitter = 0.93 + 0.14 * nextUniformRandomUnit(voice.voiceNoise);
    const double baseFundamentalHertz =
        std::clamp((waveSpeedMetersPerSecond / (9.5 * safeRadiusMeters)) * safeDoppler * pitchJitter, 75.0, 1'650.0);

    // Harder compact solids ring crisply across inharmonic stone modes; soft porous media damp rapidly into thud +
    // crunch.
    const double baseDecayRatePerSecond = 16.0 + 105.0 * (1.0 - compactnessIndex) + 32.0 * moisture;
    const double modalEnergyScale = impulseEnergyGain * (0.14 + 0.88 * compactnessIndex);

    std::uint32_t resonatorCount = 0U;
    double longestModeDurationSeconds = 0.08;
    for (std::size_t modeIndex = 0U; modeIndex < maximumModalResonatorsPerImpact; ++modeIndex) {
        const double modeDetune = 0.96 + 0.08 * nextUniformRandomUnit(voice.voiceNoise);
        const double modeFrequencyHertz = baseFundamentalHertz * elasticModalFrequencyRatios[modeIndex] * modeDetune;
        if (modeFrequencyHertz > 0.42 * static_cast<double>(safeSampleRate)) {
            continue;
        }
        const double frequencyDampingScale = 1.0 + 0.34 * static_cast<double>(modeIndex);
        const double modeDecayPerSecond = baseDecayRatePerSecond * frequencyDampingScale;
        const double dampingPerSample = std::exp(-modeDecayPerSecond / static_cast<double>(safeSampleRate));
        const double angularStep = (2.0 * std::numbers::pi * modeFrequencyHertz) / static_cast<double>(safeSampleRate);
        const double highFrequencyRollOff = std::pow(airHighTransmission, 0.20 + 0.20 * static_cast<double>(modeIndex));
        const double modeGain = modalEnergyScale * elasticModalRelativeAmplitudes[modeIndex] * highFrequencyRollOff *
                                (0.78 + 0.44 * nextUniformRandomUnit(voice.voiceNoise));

        voice.resonators[resonatorCount++] = DampedModalResonator{
            .realState = 0.0f,
            .imaginaryState = 1.0f,
            .rotationCosineDamped = static_cast<float>(dampingPerSample * std::cos(angularStep)),
            .rotationSineDamped = static_cast<float>(dampingPerSample * std::sin(angularStep)),
            .amplitudeGain = static_cast<float>(modeGain * 0.62),
        };
        longestModeDurationSeconds = std::max(longestModeDurationSeconds, 5.5 / modeDecayPerSecond);
    }

    // Hertzian contact impulse + controlled low-frequency ground/body thud scaling inversely with radius.
    const double thudFrequencyHertz =
        std::clamp((145.0 / std::pow(safeRadiusMeters / 0.22, 0.35)) * (0.78 + 0.45 * compactnessIndex) * safeDoppler,
                   48.0, 230.0);
    const double thudDecayPerSecond = 34.0 + 36.0 * (1.0 - compactnessIndex);
    voice.transientDurationSeconds = static_cast<float>(0.0014 + 0.0040 * (1.0 - compactnessIndex));
    voice.transientAmplitude =
        static_cast<float>(impulseEnergyGain * (0.28 + 0.56 * compactnessIndex) * airHighTransmission);
    voice.subThudAngularStepRadians =
        static_cast<float>((2.0 * std::numbers::pi * thudFrequencyHertz) / static_cast<double>(safeSampleRate));
    voice.subThudEnvelope = static_cast<float>(impulseEnergyGain * (0.20 + 0.22 * (1.0 - compactnessIndex)));
    voice.subThudDecayPerSample =
        static_cast<float>(std::exp(-thudDecayPerSecond / static_cast<double>(safeSampleRate)));

    // Granular micro-crush / scuff burst scales continuously with porosity (sand, gravel, snow, regolith crunch).
    const double granularFactor = std::clamp(porosity * 1.15 + (event.isFootstepContact ? 0.18 : 0.08), 0.0, 1.0);
    voice.granularScuffDurationSeconds = static_cast<float>(0.028 + 0.095 * porosity);
    voice.granularScuffRemainingSeconds = voice.granularScuffDurationSeconds;
    voice.granularScuffGain = static_cast<float>(impulseEnergyGain * granularFactor * (0.28 + 0.36 * porosity) *
                                                 (event.isFootstepContact ? 1.48 : 0.65) * airHighTransmission);
    voice.granularScuffCutoffHertz = static_cast<float>(
        std::clamp((420.0 + 1'550.0 * (0.20 + 0.80 * stiffnessIndex)) * safeDoppler, 320.0, 3'600.0));
    voice.granularScuffQualityFactor = static_cast<float>(0.95 + 0.90 * porosity);
    voice.grainImpulseRatePerSecond = static_cast<float>(150.0 + 520.0 * porosity);

    voice.leftGain = leftPanGain;
    voice.rightGain = rightPanGain;
    voice.activeResonatorCount = resonatorCount;
    voice.remainingSeconds = static_cast<float>(
        std::clamp(std::max(longestModeDurationSeconds, static_cast<double>(voice.granularScuffDurationSeconds) + 0.05),
                   0.06, 1.6));
    voice.active = true;

    // Wet contact / wading / splash automatically spawns physical Minnaert splash bubbles when fluid is present!
    const double splashStrength =
        std::clamp(event.shallowFluidDepthMeters * 4.5 + moisture * (event.isFootstepContact ? 0.25 : 0.15), 0.0, 1.0);
    if (optionalFluidState != nullptr && splashStrength > 0.08) {
        const std::uint32_t splashBubbleCount = static_cast<std::uint32_t>(3.0 + 8.0 * splashStrength);
        const double ambientPressurePascals =
            std::max(atmosphericPressureScale, 0.01) * standardAtmosphericPressurePascals;
        for (std::uint32_t bubbleIndex = 0U; bubbleIndex < splashBubbleCount; ++bubbleIndex) {
            const double radiusMeters =
                minimumBubbleRadiusMeters +
                (0.0055 - minimumBubbleRadiusMeters) * std::pow(nextUniformRandomUnit(voice.voiceNoise), 1.8);
            const double splashAmplitude =
                impulseEnergyGain * splashStrength * (0.09 + 0.10 * nextUniformRandomUnit(voice.voiceNoise));
            const double bubblePan =
                std::clamp(event.stereoPan + (nextUniformRandomUnit(voice.voiceNoise) * 2.0 - 1.0) * 0.28, -1.0, 1.0);
            spawnMinnaertBubbleVoice(*optionalFluidState, radiusMeters, ambientPressurePascals,
                                     referenceLiquidDensityKilogramsPerCubicMeter, splashAmplitude, bubblePan,
                                     safeSampleRate);
        }
    }
}

StereoAudioSample synthesizeModalImpactsAndStepsSample(ModalImpactAndFootstepState& state,
                                                       TurbulentFluidState* optionalFluidState,
                                                       const ProceduralAudioSceneParameters& parameters,
                                                       float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const float sampleDeltaSeconds = 1.0f / safeSampleRate;

    // Advance grounded walking/sprinting dual-phase heel-toe stride generator.
    if (parameters.listenerGrounded && !parameters.listenerFlying &&
        parameters.groundedStrideSpeedMetersPerSecond >= minimumStrideSpeedMetersPerSecond) {
        const double strideSpeed = std::min(parameters.groundedStrideSpeedMetersPerSecond, 12.0);
        // Step interval scales smoothly with stride speed (~0.45 s walking at 4.6 m/s, ~0.29 s sprinting at 7.2 m/s).
        const double stepDistanceMeters = nominalStrideLengthMeters * 0.5 * (0.85 + 0.04 * strideSpeed);
        state.strideDistanceAccumulatorMeters += strideSpeed * static_cast<double>(sampleDeltaSeconds);
        if (state.strideDistanceAccumulatorMeters >= stepDistanceMeters) {
            state.strideDistanceAccumulatorMeters -= stepDistanceMeters;
            const double footPan = state.nextFootIsRight ? 0.11 : -0.11;
            state.nextFootIsRight = !state.nextFootIsRight;
            const std::uint64_t stepSeed = ++state.stepSequenceCounter;
            const SolidImpactEvent heelEvent = buildSubstrateStepEvent(parameters, strideSpeed, 1.0, footPan, stepSeed);
            triggerModalSolidImpact(state, optionalFluidState, heelEvent, parameters.atmosphericPressureScale,
                                    safeSampleRate);

            // Schedule softer toe push-off contact ~75-95 ms later for authentic human stride feel.
            state.hasPendingToePushOff = true;
            state.pendingToePushOffDelaySeconds = heelToToePushOffDelaySeconds * (4.6 / std::max(strideSpeed, 2.2));
            state.pendingToePushOffEvent =
                buildSubstrateStepEvent(parameters, strideSpeed, 0.42, footPan * 0.85, stepSeed ^ 0x544F4553ULL);
            state.pendingToePushOffEvent.objectRadiusMeters = 0.15;
        }
    } else {
        state.strideDistanceAccumulatorMeters *= std::exp(-static_cast<double>(sampleDeltaSeconds) / 0.25);
    }

    if (state.hasPendingToePushOff) {
        state.pendingToePushOffDelaySeconds -= static_cast<double>(sampleDeltaSeconds);
        if (state.pendingToePushOffDelaySeconds <= 0.0) {
            state.hasPendingToePushOff = false;
            if (parameters.listenerGrounded && !parameters.listenerFlying) {
                triggerModalSolidImpact(state, optionalFluidState, state.pendingToePushOffEvent,
                                        parameters.atmosphericPressureScale, safeSampleRate);
            }
        }
    }

    float outputLeft = 0.0f;
    float outputRight = 0.0f;
    for (ModalImpactVoice& voice : state.impactVoices) {
        if (!voice.active) {
            continue;
        }

        // 1. Sum complex-rotated damped modal resonators.
        float modalSum = 0.0f;
        for (std::uint32_t modeIndex = 0U; modeIndex < voice.activeResonatorCount; ++modeIndex) {
            DampedModalResonator& mode = voice.resonators[modeIndex];
            const float nextReal =
                mode.realState * mode.rotationCosineDamped - mode.imaginaryState * mode.rotationSineDamped;
            const float nextImaginary =
                mode.realState * mode.rotationSineDamped + mode.imaginaryState * mode.rotationCosineDamped;
            mode.realState = nextReal;
            mode.imaginaryState = nextImaginary;
            modalSum += nextReal * mode.amplitudeGain;
        }

        // 2. Short Hertzian contact transient pulse + damped low-frequency sub-thud.
        float contactSample = 0.0f;
        if (voice.elapsedSeconds < voice.transientDurationSeconds) {
            const float normalizedTime = voice.elapsedSeconds / std::max(voice.transientDurationSeconds, 1.0e-5f);
            const float hertzianWindow = std::sin(std::numbers::pi_v<float> * normalizedTime);
            contactSample = hertzianWindow * hertzianWindow * voice.transientAmplitude *
                            (0.60f + 0.40f * nextPinkNoiseSample(voice.voiceNoise));
        }

        voice.subThudPhaseRadians += voice.subThudAngularStepRadians;
        const float subThudSample = std::sin(voice.subThudPhaseRadians) * voice.subThudEnvelope;
        voice.subThudEnvelope *= voice.subThudDecayPerSample;

        // 3. Stochastic granular micro-crush / scuff burst (PhISEM-style Poisson grain impulses through SVF).
        float scuffSample = 0.0f;
        if (voice.granularScuffRemainingSeconds > 0.0f) {
            const float scuffProgress =
                1.0f - (voice.granularScuffRemainingSeconds / std::max(voice.granularScuffDurationSeconds, 1.0e-4f));
            const float scuffEnvelope = std::sin(std::numbers::pi_v<float> * std::clamp(scuffProgress, 0.0f, 1.0f));
            voice.grainImpulseAccumulator += voice.grainImpulseRatePerSecond * sampleDeltaSeconds;
            float grainDrive = nextPinkNoiseSample(voice.voiceNoise) * 0.35f;
            if (voice.grainImpulseAccumulator >= 1.0f) {
                voice.grainImpulseAccumulator -= std::floor(voice.grainImpulseAccumulator);
                grainDrive += nextWhiteNoiseSample(voice.voiceNoise) * 1.45f;
            }
            scuffSample = stepStateVariableFilter(voice.scuffFilter, grainDrive, voice.granularScuffCutoffHertz,
                                                  voice.granularScuffQualityFactor, safeSampleRate)
                              .bandpass *
                          scuffEnvelope * voice.granularScuffGain;
            voice.granularScuffRemainingSeconds -= sampleDeltaSeconds;
        }

        const float monoSample = modalSum + contactSample + subThudSample + scuffSample;
        outputLeft += monoSample * voice.leftGain;
        outputRight += monoSample * voice.rightGain;

        voice.elapsedSeconds += sampleDeltaSeconds;
        voice.remainingSeconds -= sampleDeltaSeconds;
        if (voice.remainingSeconds <= 0.0f) {
            voice.active = false;
        }
    }

    return StereoAudioSample{.left = outputLeft, .right = outputRight};
}

} // namespace derivean::engine::proceduralAudio
