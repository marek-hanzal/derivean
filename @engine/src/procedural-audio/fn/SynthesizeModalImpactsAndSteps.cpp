// Cohesive procedural heavy footstep and broadband solid-impact synthesizer (#721): critically damped broadband
// ground weight thump, two-band contact strike, heavily radiation-damped mineral micro-modes, Cook (1997) PhISM
// granular crunch/debris scatter, shallow-fluid splash slosh, and bipedal gait cadence (455 lines; single owner
// of the ModalImpactAndFootstepState voice pool).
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

// Inharmonic flexural/compressional mineral mode ratios (van den Doel, Kry & Pai 2001; docs/credits.md) kept heavily
// radiation-damped (15..40 ms) so dense solids impart stony hardness without tonal drum or bell ringing.
constexpr std::array<double, maximumModalResonatorsPerImpact> elasticModalFrequencyRatios{
    1.000, 1.372, 1.946, 2.683, 3.519, 4.487, 5.612, 6.940,
};

constexpr std::array<double, maximumModalResonatorsPerImpact> elasticModalRelativeAmplitudes{
    0.85, 0.92, 0.78, 0.64, 0.50, 0.36, 0.24, 0.16,
};

[[nodiscard]] double computeSolidCharacteristicWaveSpeedMetersPerSecond(double densityKilogramsPerCubicMeter,
                                                                        double yieldStrengthPascals,
                                                                        double porosityFraction) noexcept {
    const double safeDensity = std::clamp(densityKilogramsPerCubicMeter, 250.0, 9'000.0);
    const double safeYieldStrength = std::clamp(yieldStrengthPascals, 1.0e4, 1.0e9);
    const double safePorosity = std::clamp(porosityFraction, 0.0, 0.95);
    const double effectiveModulusPascals = safeYieldStrength * 160.0 * std::pow(1.0 - 0.88 * safePorosity, 1.8);
    return std::clamp(std::sqrt(effectiveModulusPascals / safeDensity), 65.0, 6'200.0);
}

[[nodiscard]] SolidImpactEvent buildSubstrateStepEvent(const ProceduralAudioSceneParameters& parameters,
                                                       double strideSpeedMetersPerSecond, double impulseScale,
                                                       double stereoPan, bool isToePushOff,
                                                       std::uint64_t eventSeed) noexcept {
    const double clampedSpeed = std::clamp(strideSpeedMetersPerSecond, 0.4, 10.0);
    const double speedWeight = std::clamp(0.78 + 0.075 * clampedSpeed, 0.75, 1.45);
    return SolidImpactEvent{
        .impactImpulseNewtonSeconds = 18.0 * speedWeight * impulseScale,
        .objectMassKilograms = isToePushOff ? 3.2 : 8.5,
        .objectRadiusMeters = isToePushOff ? 0.12 : 0.22,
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
    // Pre-bias stride phase so walking starts cleanly with a weighted heel strike shortly after movement begins.
    state.stridePhaseAccumulator = 0.72;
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

    // Select an inactive slot or steal the voice nearest to completion.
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
    const double safeMassKilograms = std::clamp(event.objectMassKilograms, 0.15, 5'000.0);
    const double safeDoppler = std::clamp(event.dopplerPitchRatio, 0.25, 4.0);
    const double distanceMeters = std::max(event.distanceMeters, 0.35);
    const bool isToeRoll = event.isFootstepContact && safeRadiusMeters < 0.16;

    const double highAirAbsorption = surfaceAcoustics::computeAtmosphericIntensityAbsorptionPerMeter(
        surfaceAcoustics::atmosphericIntensityAbsorptionHighFrequencyPerMeter, atmosphericPressureScale);
    const double airHighTransmission =
        surfaceAcoustics::computeAirAmplitudeTransmission(distanceMeters, highAirAbsorption);

    const double distanceGain = 2.6 / (2.6 + distanceMeters);
    const double impulseEnergyGain =
        std::clamp(std::sqrt(event.impactImpulseNewtonSeconds / 14.0), 0.10, 1.65) * distanceGain * atmosphericGain;
    const auto [leftPanGain, rightPanGain] = computeConstantPowerStereoGains(event.stereoPan);
    const double massScale = std::clamp(std::pow(safeMassKilograms / 10.0, 0.22), 0.65, 2.10);
    const double randomTimbreJitter = 0.91 + 0.18 * nextUniformRandomUnit(voice.voiceNoise);

    // Layer 1: Heavy critically-damped zero-mean broadband weight thump (Q = 0.68 bandpass noise centered at
    // 65..175 Hz — tight chest-weight impact punch with zero sub-25 Hz DC drift and zero sine-drum pitch).
    const double thumpWeightFactor =
        event.isFootstepContact ? (isToeRoll ? 0.30 : 1.38) : (1.35 * std::min(massScale, 1.55));
    const double thumpDecayPerSecond =
        event.isFootstepContact ? (34.0 + 16.0 * compactnessIndex) : (18.0 + 12.0 * compactnessIndex);
    voice.lowThumpAttackSeconds =
        static_cast<float>(event.isFootstepContact ? (0.0032 + 0.0060 * porosity) : (0.0020 + 0.0070 * porosity));
    voice.lowThumpEnvelope = static_cast<float>(impulseEnergyGain * thumpWeightFactor * (1.15 + 0.45 * porosity));
    voice.lowThumpDecayPerSample =
        static_cast<float>(std::exp(-thumpDecayPerSecond / static_cast<double>(safeSampleRate)));
    voice.lowThumpStartCutoffHertz = static_cast<float>(std::clamp(
        (event.isFootstepContact ? (150.0 - 38.0 * porosity) : (135.0 / std::pow(safeRadiusMeters / 0.30, 0.25))) *
            randomTimbreJitter * safeDoppler,
        58.0, 240.0));
    voice.lowThumpEndCutoffHertz = static_cast<float>(std::clamp(
        static_cast<double>(voice.lowThumpStartCutoffHertz) * (0.50 + 0.10 * compactnessIndex), 44.0, 118.0));
    voice.lowThumpSweepRatePerSecond = static_cast<float>(event.isFootstepContact ? 26.0 : 14.0);

    // Layer 2: Broadband contact strike — mid solid body (360..1350 Hz) + dry upper fracture/heel crack (1.3..3.6 kHz).
    const double midDecayPerSecond =
        event.isFootstepContact ? (56.0 + 44.0 * compactnessIndex) : (30.0 + 24.0 * compactnessIndex);
    const double upperDecayPerSecond =
        event.isFootstepContact ? (98.0 + 82.0 * compactnessIndex) : (52.0 + 48.0 * compactnessIndex);
    voice.strikeAttackSeconds = static_cast<float>(0.0006 + 0.0055 * porosity);
    voice.midStrikeEnvelope = static_cast<float>(impulseEnergyGain * (isToeRoll ? 0.65 : 1.55) *
                                                 (0.42 + 0.92 * compactnessIndex) * airHighTransmission);
    voice.midStrikeDecayPerSample =
        static_cast<float>(std::exp(-midDecayPerSecond / static_cast<double>(safeSampleRate)));
    voice.midStrikeCutoffHertz = static_cast<float>(
        std::clamp((340.0 + 780.0 * compactnessIndex) * randomTimbreJitter * safeDoppler, 210.0, 2'800.0));

    voice.upperCrackEnvelope =
        static_cast<float>(impulseEnergyGain * (event.isFootstepContact ? (isToeRoll ? 0.28 : 0.62) : 1.25) *
                           (0.08 + 0.98 * compactnessIndex) * (1.0 - 0.40 * moisture) * airHighTransmission);
    voice.upperCrackDecayPerSample =
        static_cast<float>(std::exp(-upperDecayPerSecond / static_cast<double>(safeSampleRate)));
    voice.upperCrackCutoffHertz = static_cast<float>(
        std::clamp((1'150.0 + 1'950.0 * compactnessIndex) * randomTimbreJitter * safeDoppler, 650.0, 5'800.0));

    // Layer 3: Subtle ultra-heavily-damped mineral micro-modes (12..32 ms total decay -> stony hardness, zero drum
    // ring).
    std::uint32_t resonatorCount = 0U;
    if (compactnessIndex > 0.35 && !isToeRoll) {
        const double baseFundamentalHertz = std::clamp(
            (waveSpeedMetersPerSecond / (8.2 * safeRadiusMeters)) * safeDoppler * randomTimbreJitter, 240.0, 1'600.0);
        // High radiation damping into ground + shoe sole prevents any musical sustain or bongo resonance.
        const double baseModeDecayPerSecond =
            (event.isFootstepContact ? 260.0 : 145.0) + 290.0 * (1.0 - compactnessIndex) + 110.0 * moisture;
        const double modalMixScale = impulseEnergyGain * (event.isFootstepContact ? 0.08 : 0.24) *
                                     std::clamp((compactnessIndex - 0.35) / 0.65, 0.0, 1.0);
        for (std::size_t modeIndex = 0U; modeIndex < maximumModalResonatorsPerImpact; ++modeIndex) {
            const double modeDetune = 0.94 + 0.12 * nextUniformRandomUnit(voice.voiceNoise);
            const double modeFrequencyHertz =
                baseFundamentalHertz * elasticModalFrequencyRatios[modeIndex] * modeDetune;
            if (modeFrequencyHertz > 0.42 * static_cast<double>(safeSampleRate)) {
                continue;
            }
            const double modeDecayPerSecond = baseModeDecayPerSecond * (1.0 + 0.38 * static_cast<double>(modeIndex));
            const double dampingPerSample = std::exp(-modeDecayPerSecond / static_cast<double>(safeSampleRate));
            const double angularStep =
                (2.0 * std::numbers::pi * modeFrequencyHertz) / static_cast<double>(safeSampleRate);
            const double highRollOff = std::pow(airHighTransmission, 0.25 + 0.20 * static_cast<double>(modeIndex));
            voice.resonators[resonatorCount++] = DampedModalResonator{
                .realState = 0.0f,
                .imaginaryState = 1.0f,
                .rotationCosineDamped = static_cast<float>(dampingPerSample * std::cos(angularStep)),
                .rotationSineDamped = static_cast<float>(dampingPerSample * std::sin(angularStep)),
                .amplitudeGain =
                    static_cast<float>(modalMixScale * elasticModalRelativeAmplitudes[modeIndex] * highRollOff *
                                       (0.75 + 0.50 * nextUniformRandomUnit(voice.voiceNoise))),
            };
        }
    }

    // Layer 4: Cook (1997) PhISM stochastic granular crunch (footsteps) or post-impact pebble/clast scatter (impacts).
    if (event.isFootstepContact) {
        voice.granularDurationSeconds =
            static_cast<float>(isToeRoll ? (0.075 + 0.085 * porosity) : (0.065 + 0.165 * porosity));
        const double crunchIntensity = isToeRoll ? (0.45 + 0.88 * porosity) : (0.32 + 1.25 * porosity);
        voice.granularBaseGain = static_cast<float>(impulseEnergyGain * crunchIntensity * 0.95 *
                                                    (1.0 - 0.35 * moisture) * airHighTransmission);
        voice.granularHighGain =
            static_cast<float>(impulseEnergyGain * (0.18 + 0.92 * porosity) * (isToeRoll ? 0.52 : 0.70) *
                               (1.0 - 0.45 * moisture) * airHighTransmission);
        voice.granularLowCutoffHertz = static_cast<float>(
            std::clamp((420.0 + 540.0 * (1.0 - 0.42 * porosity)) * randomTimbreJitter * safeDoppler, 260.0, 1'500.0));
        voice.granularHighCutoffHertz = static_cast<float>(std::clamp(
            (1'850.0 + 1'550.0 * (0.35 + 0.65 * stiffnessIndex)) * randomTimbreJitter * safeDoppler, 1'050.0, 4'500.0));
        voice.grainImpulseRatePerSecond = static_cast<float>(95.0 + 560.0 * porosity);
        voice.grainDecayBias = 0.0f;
    } else {
        // Heavy solid impact scatters discrete tumbling mineral chips/pebbles over 340..540 ms after the main slam.
        voice.granularDurationSeconds =
            static_cast<float>(0.34 + 0.20 * std::clamp(massScale * 0.7 + porosity * 0.3, 0.0, 1.0));
        voice.granularBaseGain = static_cast<float>(impulseEnergyGain * (0.68 + 0.45 * porosity) * airHighTransmission);
        voice.granularHighGain =
            static_cast<float>(impulseEnergyGain * (0.72 + 0.58 * compactnessIndex) * airHighTransmission);
        voice.granularLowCutoffHertz = static_cast<float>(
            std::clamp((520.0 + 640.0 * compactnessIndex) * randomTimbreJitter * safeDoppler, 280.0, 2'400.0));
        voice.granularHighCutoffHertz = static_cast<float>(
            std::clamp((1'650.0 + 1'850.0 * compactnessIndex) * randomTimbreJitter * safeDoppler, 900.0, 5'400.0));
        voice.grainImpulseRatePerSecond = static_cast<float>(34.0 + 42.0 * (0.4 + 0.6 * porosity));
        voice.grainDecayBias = 2.8f;
    }
    voice.granularRemainingSeconds = voice.granularDurationSeconds;
    // Natural physical upper-band roll-off removes synthetic >5.5 kHz white-noise hiss while preserving mineral grit.
    voice.voiceWarmthCutoffHertz = static_cast<float>(
        std::clamp((event.isFootstepContact ? (2'800.0 + 1'900.0 * (compactnessIndex * 0.5 + porosity * 0.5))
                                            : (3'200.0 + 2'100.0 * compactnessIndex)) *
                       safeDoppler * (0.55 + 0.45 * airHighTransmission),
                   1'800.0, 6'800.0));

    // Layer 5: Shallow liquid wading slosh + droplet spray + restrained secondary Minnaert splash bubbles.
    const double splashStrength =
        std::clamp(event.shallowFluidDepthMeters * 5.0 + moisture * (event.isFootstepContact ? 0.28 : 0.18), 0.0, 1.0);
    if (splashStrength > 0.08) {
        voice.splashDurationSeconds = static_cast<float>(isToeRoll ? 0.095 : (0.145 + 0.065 * splashStrength));
        voice.splashRemainingSeconds = voice.splashDurationSeconds;
        voice.splashGain =
            static_cast<float>(impulseEnergyGain * splashStrength * (isToeRoll ? 0.55 : 0.95) * airHighTransmission);
        voice.splashStartCutoffHertz = static_cast<float>(340.0 * safeDoppler);
        voice.splashEndCutoffHertz = static_cast<float>(std::clamp(1'950.0 * safeDoppler, 800.0, 5'200.0));

        if (optionalFluidState != nullptr && !isToeRoll) {
            const std::uint32_t splashBubbleCount = static_cast<std::uint32_t>(2.0 + 5.0 * splashStrength);
            const double ambientPressurePascals =
                std::max(atmosphericPressureScale, 0.01) * standardAtmosphericPressurePascals;
            for (std::uint32_t bubbleIndex = 0U; bubbleIndex < splashBubbleCount; ++bubbleIndex) {
                const double radiusMeters =
                    minimumBubbleRadiusMeters +
                    (0.0042 - minimumBubbleRadiusMeters) * std::pow(nextUniformRandomUnit(voice.voiceNoise), 1.7);
                const double splashAmplitude =
                    impulseEnergyGain * splashStrength * (0.045 + 0.055 * nextUniformRandomUnit(voice.voiceNoise));
                const double bubblePan = std::clamp(
                    event.stereoPan + (nextUniformRandomUnit(voice.voiceNoise) * 2.0 - 1.0) * 0.30, -1.0, 1.0);
                spawnMinnaertBubbleVoice(*optionalFluidState, radiusMeters, ambientPressurePascals,
                                         referenceLiquidDensityKilogramsPerCubicMeter, splashAmplitude, bubblePan,
                                         safeSampleRate);
            }
        }
    }

    voice.leftGain = leftPanGain;
    voice.rightGain = rightPanGain;
    voice.activeResonatorCount = resonatorCount;
    const double thumpTailSeconds = 4.6 / thumpDecayPerSecond;
    const double totalDurationSeconds =
        std::max({thumpTailSeconds, static_cast<double>(voice.granularDurationSeconds) + 0.06,
                  static_cast<double>(voice.splashDurationSeconds) + 0.06});
    voice.remainingSeconds = static_cast<float>(std::clamp(totalDurationSeconds, 0.09, 0.85));
    voice.active = true;
}

StereoAudioSample synthesizeModalImpactsAndStepsSample(ModalImpactAndFootstepState& state,
                                                       TurbulentFluidState* optionalFluidState,
                                                       const ProceduralAudioSceneParameters& parameters,
                                                       float sampleRateHertz) noexcept {
    const float safeSampleRate = std::max(sampleRateHertz, 8'000.0f);
    const float sampleDeltaSeconds = 1.0f / safeSampleRate;

    // Natural human bipedal cadence (~1.32 Hz slow walk, ~1.88 Hz standard walk, ~2.67 Hz sprint),
    // decoupled from planetary-scale horizontal traversal speed so footsteps feel weighted and grounded.
    if (parameters.listenerGrounded && !parameters.listenerFlying &&
        parameters.groundedStrideSpeedMetersPerSecond >= minimumStrideSpeedMetersPerSecond) {
        const double strideSpeed = std::min(parameters.groundedStrideSpeedMetersPerSecond, 12.0);
        const double stepsPerSecond = std::clamp(1.05 + 0.18 * strideSpeed, 1.15, 2.90);
        state.stridePhaseAccumulator += stepsPerSecond * static_cast<double>(sampleDeltaSeconds);
        if (state.stridePhaseAccumulator >= 1.0) {
            state.stridePhaseAccumulator -= 1.0;
            const bool rightFoot = state.nextFootIsRight;
            state.nextFootIsRight = !state.nextFootIsRight;
            const double footPan = rightFoot ? 0.13 : -0.13;
            const double footAsymmetry = rightFoot ? 1.03 : 0.96;
            const std::uint64_t stepSeed = ++state.stepSequenceCounter;
            const SolidImpactEvent heelEvent =
                buildSubstrateStepEvent(parameters, strideSpeed, footAsymmetry, footPan, false, stepSeed);
            triggerModalSolidImpact(state, optionalFluidState, heelEvent, parameters.atmosphericPressureScale,
                                    safeSampleRate);

            // Schedule subtle cohesive ball-of-foot / toe roll ~85..100 ms later (~16.5% of step interval).
            state.hasPendingToePushOff = true;
            state.pendingToePushOffDelaySeconds = std::clamp(0.165 / stepsPerSecond, 0.072, 0.115);
            state.pendingToePushOffEvent = buildSubstrateStepEvent(parameters, strideSpeed, 0.34 * footAsymmetry,
                                                                   footPan * 0.85, true, stepSeed ^ 0x544F4553ULL);
        }
    } else {
        const double restRelaxAlpha = 1.0 - std::exp(-static_cast<double>(sampleDeltaSeconds) / 0.30);
        state.stridePhaseAccumulator += (0.65 - state.stridePhaseAccumulator) * restRelaxAlpha;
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

        const float pink = nextPinkNoiseSample(voice.voiceNoise);
        const float white = nextWhiteNoiseSample(voice.voiceNoise);

        // 1. Critically damped zero-mean broadband ground weight / thump (Q = 0.68 bandpass -> tight punch, zero DC).
        const float thumpAttackGain =
            std::clamp(voice.elapsedSeconds / std::max(voice.lowThumpAttackSeconds, 1.0e-4f), 0.0f, 1.0f);
        const float sweepDecay = std::exp(-voice.elapsedSeconds * voice.lowThumpSweepRatePerSecond);
        const float thumpCutoff =
            voice.lowThumpEndCutoffHertz + (voice.lowThumpStartCutoffHertz - voice.lowThumpEndCutoffHertz) * sweepDecay;
        const float thumpDrive = (pink * 1.15f + white * 0.35f) * voice.lowThumpEnvelope * thumpAttackGain;
        const float lowThumpSample =
            stepStateVariableFilter(voice.lowThumpFilter, thumpDrive, thumpCutoff, 0.68f, safeSampleRate).bandpass *
            2.25f;
        voice.lowThumpEnvelope *= voice.lowThumpDecayPerSample;

        // 2. Broadband solid strike (mid body + dry upper fracture/tread crack).
        const float strikeAttackGain =
            std::clamp(voice.elapsedSeconds / std::max(voice.strikeAttackSeconds, 1.0e-4f), 0.0f, 1.0f);
        const float midStrikeSample =
            stepStateVariableFilter(voice.midStrikeFilter,
                                    (pink * 0.55f + white * 0.55f) * voice.midStrikeEnvelope * strikeAttackGain,
                                    voice.midStrikeCutoffHertz, 0.80f, safeSampleRate)
                .bandpass;
        const float upperCrackSample =
            stepStateVariableFilter(voice.upperCrackFilter, white * voice.upperCrackEnvelope * strikeAttackGain,
                                    voice.upperCrackCutoffHertz, 0.78f, safeSampleRate)
                .bandpass;
        voice.midStrikeEnvelope *= voice.midStrikeDecayPerSample;
        voice.upperCrackEnvelope *= voice.upperCrackDecayPerSample;

        // 3. Heavily radiation-damped mineral micro-modes (12..32 ms stone texture).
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

        // 4. Cook (1997) PhISM stochastic granular crunch / rolling grit / discrete tumbling rock debris scatter.
        float granularSample = 0.0f;
        if (voice.granularRemainingSeconds > 0.0f) {
            const float progress =
                1.0f - (voice.granularRemainingSeconds / std::max(voice.granularDurationSeconds, 1.0e-4f));
            const float clampedProgress = std::clamp(progress, 0.0f, 1.0f);
            const float archEnvelope = std::sin(std::numbers::pi_v<float> * clampedProgress);
            const bool isDiscreteDebrisScatter = voice.grainDecayBias > 0.0f;
            const float decayEnvelope =
                isDiscreteDebrisScatter ? std::exp(-voice.grainDecayBias * clampedProgress) : 1.0f;
            const float instantaneousRate = voice.grainImpulseRatePerSecond * (0.25f + 0.75f * decayEnvelope);
            voice.grainImpulseAccumulator += instantaneousRate * sampleDeltaSeconds;

            float grainImpulse = 0.0f;
            if (voice.grainImpulseAccumulator >= 1.0f) {
                voice.grainImpulseAccumulator -= std::floor(voice.grainImpulseAccumulator);
                const float randomBounce = static_cast<float>(nextUniformRandomUnit(voice.voiceNoise));
                if (!isDiscreteDebrisScatter || randomBounce > 0.28f) {
                    const float grainAmplitude = 0.35f + 1.55f * randomBounce * randomBounce;
                    grainImpulse = nextWhiteNoiseSample(voice.voiceNoise) * grainAmplitude;
                    voice.grainBurstEnvelope = std::min(voice.grainBurstEnvelope + grainAmplitude * 0.85f, 1.8f);
                }
            }
            voice.grainBurstEnvelope *= std::exp(-190.0f * sampleDeltaSeconds);
            const float continuousBed = isDiscreteDebrisScatter ? 0.05f : 0.32f;
            const float burstDrive = isDiscreteDebrisScatter
                                         ? (voice.grainBurstEnvelope * (pink * 0.55f + white * 0.45f))
                                         : (grainImpulse * 0.95f);
            const float grainDriveLow = (pink * continuousBed + burstDrive) * archEnvelope * decayEnvelope;
            const float grainDriveHigh = (white * (continuousBed * 0.65f) + burstDrive * 1.15f + grainImpulse * 0.45f) *
                                         archEnvelope * decayEnvelope;
            const float lowGrit = stepStateVariableFilter(voice.granularLowFilter, grainDriveLow,
                                                          voice.granularLowCutoffHertz, 0.85f, safeSampleRate)
                                      .bandpass *
                                  voice.granularBaseGain;
            const float highGrit = stepStateVariableFilter(voice.granularHighFilter, grainDriveHigh,
                                                           voice.granularHighCutoffHertz, 0.90f, safeSampleRate)
                                       .bandpass *
                                   voice.granularHighGain;
            granularSample = lowGrit + highGrit;
            voice.granularRemainingSeconds -= sampleDeltaSeconds;
        }

        // 5. Sweeping broadband shallow-fluid splash slosh & spray.
        float splashSample = 0.0f;
        if (voice.splashRemainingSeconds > 0.0f) {
            const float progress =
                1.0f - (voice.splashRemainingSeconds / std::max(voice.splashDurationSeconds, 1.0e-4f));
            const float clampedProgress = std::clamp(progress, 0.0f, 1.0f);
            const float splashEnvelope = std::sin(std::numbers::pi_v<float> * std::pow(clampedProgress, 0.72f)) *
                                         (1.0f - 0.35f * clampedProgress);
            const float sweepCutoff = voice.splashStartCutoffHertz +
                                      (voice.splashEndCutoffHertz - voice.splashStartCutoffHertz) * clampedProgress;
            const float sloshDrive = (pink * 0.55f + white * 0.45f) * splashEnvelope * voice.splashGain;
            const auto splashFilterOutputs =
                stepStateVariableFilter(voice.splashSloshFilter, sloshDrive, sweepCutoff, 0.95f, safeSampleRate);
            splashSample = splashFilterOutputs.bandpass * 0.90f + splashFilterOutputs.highpass * 0.22f;
            voice.splashRemainingSeconds -= sampleDeltaSeconds;
        }

        const float rawMonoSample =
            (lowThumpSample + midStrikeSample + upperCrackSample + modalSum + granularSample + splashSample) * 1.55f;
        const float monoSample = stepStateVariableFilter(voice.voiceWarmthFilter, rawMonoSample,
                                                         voice.voiceWarmthCutoffHertz, 0.707f, safeSampleRate)
                                     .lowpass;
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
