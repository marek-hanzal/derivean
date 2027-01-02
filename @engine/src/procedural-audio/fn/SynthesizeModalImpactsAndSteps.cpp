// Cohesive purely event-driven procedural footstep and solid-impact synthesizer (#721): cushioned material-dominant
// human rolling gait, Hertz (1882) / Akay & Hodgson (1978) acceleration-noise contact transient, constant-Q
// Hertz-driven mineral modal bank (van den Doel, Kry & Pai 2001), Cook (1997) PhISM substrate shear/crunch,
// shallow-fluid splash slosh, and scale-aware RMS voice coalescing (802 lines; single owner of
// ModalImpactAndFootstepState).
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

constexpr float impactCoalescingWindowSeconds = 0.018f;
constexpr float impactCoalescingMaximumPanDelta = 0.25f;

// Dense inharmonic mineral modal ratios (van den Doel, Kry & Pai 2001; docs/credits.md) split into heavily
// half-space-damped contact-patch modes and higher constant-Q projectile body modes excited by the Hertz contact pulse.
constexpr std::size_t contactPatchModalCount = 6U;
constexpr std::size_t solidBodyModalCount = maximumModalResonatorsPerImpact - contactPatchModalCount;

constexpr std::array<double, contactPatchModalCount> contactPatchModalFrequencyRatios{
    1.000, 1.318, 1.714, 2.192, 2.768, 3.445,
};

constexpr std::array<double, contactPatchModalCount> contactPatchModalRelativeAmplitudes{
    0.68, 0.84, 0.90, 0.76, 0.58, 0.42,
};

constexpr std::array<double, solidBodyModalCount> solidBodyModalFrequencyRatios{
    1.000, 1.243, 1.531, 1.874, 2.286, 2.762, 3.314, 3.948, 4.685, 5.524,
};

constexpr std::array<double, solidBodyModalCount> solidBodyModalRelativeAmplitudes{
    0.78, 0.95, 1.00, 0.88, 0.76, 0.64, 0.52, 0.41, 0.31, 0.22,
};

[[nodiscard]] double sanitizeFiniteClamped(double value, double fallbackValue, double minimumValue,
                                           double maximumValue) noexcept {
    return std::isfinite(value) ? std::clamp(value, minimumValue, maximumValue) : fallbackValue;
}

[[nodiscard]] double computeEffectiveElasticModulusPascals(double yieldStrengthPascals,
                                                           double porosityFraction) noexcept {
    const double safeYieldStrength = sanitizeFiniteClamped(yieldStrengthPascals, 5.0e7, 1.0e4, 1.0e9);
    const double safePorosity = sanitizeFiniteClamped(porosityFraction, 0.10, 0.0, 0.95);
    return safeYieldStrength * 160.0 * std::pow(1.0 - 0.88 * safePorosity, 1.8);
}

[[nodiscard]] double computeSolidCharacteristicWaveSpeedMetersPerSecond(double densityKilogramsPerCubicMeter,
                                                                        double yieldStrengthPascals,
                                                                        double porosityFraction) noexcept {
    const double safeDensity = sanitizeFiniteClamped(densityKilogramsPerCubicMeter, 2'600.0, 250.0, 9'000.0);
    const double effectiveModulusPascals =
        computeEffectiveElasticModulusPascals(yieldStrengthPascals, porosityFraction);
    return std::clamp(std::sqrt(effectiveModulusPascals / safeDensity), 65.0, 6'200.0);
}

[[nodiscard]] SolidImpactEvent buildSubstrateStepEvent(const ProceduralAudioSceneParameters& parameters,
                                                       double strideSpeedMetersPerSecond, double impulseScale,
                                                       double stereoPan, bool isToePushOff,
                                                       std::uint64_t eventSeed) noexcept {
    const double clampedSpeed = std::clamp(strideSpeedMetersPerSecond, 0.4, 10.0);
    const double speedWeight = std::clamp(0.75 + 0.065 * clampedSpeed, 0.72, 1.35);
    return SolidImpactEvent{
        .impactImpulseNewtonSeconds = 16.0 * speedWeight * impulseScale,
        .objectMassKilograms = isToePushOff ? 2.5 : 7.5,
        .objectRadiusMeters = isToePushOff ? 0.11 : 0.22,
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

[[nodiscard]] float combineRootMeanSquareEnergy(float existingAmplitude, float incomingAmplitude,
                                                float ceilingAmplitude) noexcept {
    const float safeExisting = std::isfinite(existingAmplitude) ? std::max(existingAmplitude, 0.0f) : 0.0f;
    const float safeIncoming = std::isfinite(incomingAmplitude) ? std::max(incomingAmplitude, 0.0f) : 0.0f;
    const float combined = std::hypot(safeExisting, safeIncoming);
    return std::min(combined, ceilingAmplitude);
}

struct CoalescedImpactContribution {
    bool isSmallFragment = false;
    float stereoPan = 0.0f;
    float lowThumpEnvelope = 0.0f;
    float midStrikeEnvelope = 0.0f;
    float upperCrackEnvelope = 0.0f;
    float granularBaseGain = 0.0f;
    float granularHighGain = 0.0f;
    float granularDurationSeconds = 0.0f;
    float splashGain = 0.0f;
    float splashDurationSeconds = 0.0f;
    float splashStartCutoffHertz = 320.0f;
    float splashEndCutoffHertz = 1'750.0f;
    float remainingSeconds = 0.0f;
};

// Coalesces near-simultaneous same-scale, same-direction contact bursts (e.g., dense rockslides or ejecta showers)
// into an existing active voice using power-conserving RMS energy addition so voice count and CPU cost stay bounded
// without letting small dry fragments swallow or truncate heavy wet boulder impacts.
[[nodiscard]] bool tryCoalesceIntoActiveVoice(ModalImpactAndFootstepState& state,
                                              const CoalescedImpactContribution& contribution) noexcept {
    const float clampedPan =
        std::isfinite(contribution.stereoPan) ? std::clamp(contribution.stereoPan, -1.0f, 1.0f) : 0.0f;
    std::size_t bestIndex = state.impactVoices.size();
    float smallestPanDelta = impactCoalescingMaximumPanDelta + 1.0f;
    for (std::size_t voiceIndex = 0U; voiceIndex < state.impactVoices.size(); ++voiceIndex) {
        const ModalImpactVoice& candidate = state.impactVoices[voiceIndex];
        if (!candidate.active || candidate.isFootstepContact ||
            candidate.isSmallFragment != contribution.isSmallFragment ||
            candidate.elapsedSeconds > impactCoalescingWindowSeconds) {
            continue;
        }
        const float panDelta = std::abs(candidate.stereoPan - clampedPan);
        if (panDelta <= impactCoalescingMaximumPanDelta && panDelta < smallestPanDelta) {
            smallestPanDelta = panDelta;
            bestIndex = voiceIndex;
        }
    }
    if (bestIndex >= state.impactVoices.size()) {
        return false;
    }
    ModalImpactVoice& target = state.impactVoices[bestIndex];
    target.lowThumpEnvelope = combineRootMeanSquareEnergy(target.lowThumpEnvelope, contribution.lowThumpEnvelope, 2.4f);
    target.midStrikeEnvelope =
        combineRootMeanSquareEnergy(target.midStrikeEnvelope, contribution.midStrikeEnvelope, 2.2f);
    target.upperCrackEnvelope =
        combineRootMeanSquareEnergy(target.upperCrackEnvelope, contribution.upperCrackEnvelope, 2.0f);
    target.granularBaseGain = combineRootMeanSquareEnergy(target.granularBaseGain, contribution.granularBaseGain, 1.8f);
    target.granularHighGain = combineRootMeanSquareEnergy(target.granularHighGain, contribution.granularHighGain, 1.8f);
    if ((contribution.granularBaseGain > 0.0f || contribution.granularHighGain > 0.0f) &&
        contribution.granularDurationSeconds > 0.0f) {
        target.granularDurationSeconds = std::max(target.granularDurationSeconds, contribution.granularDurationSeconds);
        target.granularRemainingSeconds =
            std::max(target.granularRemainingSeconds, contribution.granularDurationSeconds);
    }
    target.splashGain = combineRootMeanSquareEnergy(target.splashGain, contribution.splashGain, 1.8f);
    if (contribution.splashGain > 0.0f && contribution.splashDurationSeconds > 0.0f) {
        if (target.splashDurationSeconds <= 0.0f) {
            target.splashStartCutoffHertz = contribution.splashStartCutoffHertz;
            target.splashEndCutoffHertz = contribution.splashEndCutoffHertz;
        }
        target.splashDurationSeconds = std::max(target.splashDurationSeconds, contribution.splashDurationSeconds);
        target.splashRemainingSeconds = std::max(target.splashRemainingSeconds, contribution.splashDurationSeconds);
    }
    target.remainingSeconds = std::max(target.remainingSeconds, contribution.remainingSeconds);
    ++state.coalescedImpactCount;
    return true;
}

} // namespace

void initializeModalImpactAndFootstepState(ModalImpactAndFootstepState& state, std::uint64_t seed) noexcept {
    state = {};
    // Pre-bias stride phase so walking begins smoothly with a gentle rolling step shortly after movement starts.
    state.stridePhaseAccumulator = 0.72;
    state.stepSequenceCounter = seed == 0U ? 1U : seed;
}

void triggerModalSolidImpact(ModalImpactAndFootstepState& state, TurbulentFluidState* optionalFluidState,
                             const SolidImpactEvent& event, double atmosphericPressureScale,
                             float sampleRateHertz) noexcept {
    const float safeSampleRate = std::isfinite(sampleRateHertz) ? std::max(sampleRateHertz, 8'000.0f) : 48'000.0f;
    const double safePressureScale = std::isfinite(atmosphericPressureScale) ? atmosphericPressureScale : 0.0;
    const double atmosphericGain = surfaceAcoustics::computeAtmosphericAcousticTransmissionGain(safePressureScale);
    if (atmosphericGain <= 1.0e-5 || !std::isfinite(event.impactImpulseNewtonSeconds) ||
        !(event.impactImpulseNewtonSeconds > 0.0)) {
        return;
    }

    const double porosity = sanitizeFiniteClamped(event.porosityFraction, 0.10, 0.0, 0.95);
    const double moisture = sanitizeFiniteClamped(event.moistureFraction, 0.0, 0.0, 1.0);
    const double safeYieldStrength = sanitizeFiniteClamped(event.yieldStrengthPascals, 5.0e7, 1.0e4, 1.0e9);
    const double safeDensity = sanitizeFiniteClamped(event.densityKilogramsPerCubicMeter, 2'600.0, 250.0, 9'000.0);
    const double stiffnessIndex = std::clamp((std::log10(safeYieldStrength) - 4.0) / 5.0, 0.0, 1.0);
    const double compactnessIndex = std::clamp((1.0 - porosity) * (0.45 + 0.55 * stiffnessIndex), 0.0, 1.0);
    const double waveSpeedMetersPerSecond =
        computeSolidCharacteristicWaveSpeedMetersPerSecond(safeDensity, safeYieldStrength, porosity);
    const double safeRadiusMeters = sanitizeFiniteClamped(event.objectRadiusMeters, 0.25, 0.012, 6.0);
    const double safeMassKilograms = sanitizeFiniteClamped(event.objectMassKilograms, 10.0, 0.03, 5'000.0);
    const double safeDoppler = sanitizeFiniteClamped(event.dopplerPitchRatio, 1.0, 0.25, 4.0);
    const double distanceMeters = sanitizeFiniteClamped(event.distanceMeters, 2.0, 0.35, 1.0e5);
    const double safeShallowFluidDepth = sanitizeFiniteClamped(event.shallowFluidDepthMeters, 0.0, 0.0, 10.0);
    const double safeStereoPan = sanitizeFiniteClamped(event.stereoPan, 0.0, -1.0, 1.0);
    const bool isToeRoll = event.isFootstepContact && safeRadiusMeters < 0.16;
    const bool isSmallFragment = !event.isFootstepContact && safeRadiusMeters < 0.045;
    const double effectiveModulusPascals = computeEffectiveElasticModulusPascals(safeYieldStrength, porosity);
    const double impactSpeedMetersPerSecond =
        std::clamp(event.impactImpulseNewtonSeconds / safeMassKilograms, 0.18, 45.0);
    // Hertz (1882) & Akay & Hodgson (1978) rough-mineral contact duration: slightly rounded (~0.32..0.75 ms for hard
    // stone vs 0.16 ms for polished glass) so stone modes across 400..4500 Hz excite cleanly without glassy clicks.
    const double scaledMassRatio = std::pow(safeMassKilograms / 1.35, 0.95);
    const double seismicMassCoupling = std::clamp(scaledMassRatio / (0.65 + scaledMassRatio), 0.015, 0.95);
    const double facetedContactRadiusMeters = std::max(safeRadiusMeters * 0.30, 0.009);
    const double roughMineralContactFloorSeconds = 0.00016 + 0.00014 * seismicMassCoupling;
    const double hertzContactSeconds =
        std::clamp(roughMineralContactFloorSeconds + 2.94 * facetedContactRadiusMeters *
                                                         std::pow(safeDensity / effectiveModulusPascals, 0.4) *
                                                         std::pow(impactSpeedMetersPerSecond, -0.2) / safeDoppler,
                   0.00024, 0.018);

    const double highAirAbsorption = surfaceAcoustics::computeAtmosphericIntensityAbsorptionPerMeter(
        surfaceAcoustics::atmosphericIntensityAbsorptionHighFrequencyPerMeter, safePressureScale);
    const double airHighTransmission =
        surfaceAcoustics::computeAirAmplitudeTransmission(distanceMeters, highAirAbsorption);

    const double distanceGain = 2.6 / (2.6 + distanceMeters);
    const double impulseEnergyGain =
        std::clamp(std::sqrt(event.impactImpulseNewtonSeconds / 14.0), 0.04, 1.65) * distanceGain * atmosphericGain;
    const double splashStrength =
        std::clamp(safeShallowFluidDepth * 5.2 + moisture * (event.isFootstepContact ? 0.26 : 0.16), 0.0, 1.0);

    // Pre-compute non-footstep impact envelopes so burst collisions coalesce cleanly before consuming another voice.
    if (!event.isFootstepContact) {
        const double previewThumpDecayPerSecond =
            std::clamp(132.0 - 94.0 * seismicMassCoupling - 22.0 * porosity, 24.0, 145.0);
        const float previewGranularDuration =
            isSmallFragment ? 0.0f : static_cast<float>(0.036 + 0.030 * seismicMassCoupling + 0.064 * porosity);
        const bool hasPreviewSplash = splashStrength > 0.08 && !isSmallFragment;
        const float previewSplashDuration = hasPreviewSplash ? 0.22f : 0.0f;
        const double previewThumpTail = isSmallFragment ? 0.055 : (4.2 / previewThumpDecayPerSecond);
        const double previewTotalDuration =
            std::max({previewThumpTail, static_cast<double>(previewGranularDuration) + 0.025,
                      static_cast<double>(previewSplashDuration) + 0.06});
        const double previewThumpWeight = (0.06 + 1.85 * seismicMassCoupling) * (0.80 + 0.50 * porosity);
        const double highBrightnessScale = 1.0 - 0.42 * seismicMassCoupling;
        const CoalescedImpactContribution contribution{
            .isSmallFragment = isSmallFragment,
            .stereoPan = static_cast<float>(safeStereoPan),
            .lowThumpEnvelope = static_cast<float>(impulseEnergyGain * previewThumpWeight),
            .midStrikeEnvelope = static_cast<float>(impulseEnergyGain * (isSmallFragment ? 0.85 : 1.75) *
                                                    (0.38 + 0.82 * compactnessIndex) * airHighTransmission),
            .upperCrackEnvelope =
                static_cast<float>(impulseEnergyGain * 1.08 * highBrightnessScale * (0.12 + 0.88 * compactnessIndex) *
                                   (1.0 - 0.30 * moisture) * airHighTransmission),
            .granularBaseGain = isSmallFragment ? 0.0f
                                                : static_cast<float>(impulseEnergyGain * (0.56 + 0.46 * porosity) *
                                                                     airHighTransmission),
            .granularHighGain = isSmallFragment ? 0.0f
                                                : static_cast<float>(impulseEnergyGain * (0.30 + 0.30 * porosity) *
                                                                     highBrightnessScale * airHighTransmission),
            .granularDurationSeconds = previewGranularDuration,
            .splashGain = hasPreviewSplash
                              ? static_cast<float>(impulseEnergyGain * splashStrength * 1.15 * airHighTransmission)
                              : 0.0f,
            .splashDurationSeconds = previewSplashDuration,
            .splashStartCutoffHertz = static_cast<float>(320.0 * safeDoppler),
            .splashEndCutoffHertz = static_cast<float>(std::clamp(1'750.0 * safeDoppler, 800.0, 4'800.0)),
            .remainingSeconds = static_cast<float>(std::clamp(previewTotalDuration, 0.045, 0.55)),
        };
        if (tryCoalesceIntoActiveVoice(state, contribution)) {
            return;
        }
    }

    // Select an inactive slot or steal the quietest / nearest-to-completion voice for bounded real-time polyphony.
    std::size_t chosenSlot = 0U;
    float minimumPriorityScore = 1.0e9f;
    for (std::size_t voiceIndex = 0U; voiceIndex < state.impactVoices.size(); ++voiceIndex) {
        if (!state.impactVoices[voiceIndex].active) {
            chosenSlot = voiceIndex;
            break;
        }
        const ModalImpactVoice& candidate = state.impactVoices[voiceIndex];
        const float liveEnergy = candidate.lowThumpEnvelope + candidate.midStrikeEnvelope + candidate.granularBaseGain +
                                 candidate.splashGain;
        const float priorityScore = candidate.remainingSeconds * (0.25f + liveEnergy);
        if (priorityScore < minimumPriorityScore) {
            minimumPriorityScore = priorityScore;
            chosenSlot = voiceIndex;
        }
    }

    ModalImpactVoice& voice = state.impactVoices[chosenSlot];
    voice = {};
    voice.isFootstepContact = event.isFootstepContact;
    voice.isSmallFragment = isSmallFragment;
    voice.stereoPan = static_cast<float>(safeStereoPan);
    voice.voiceNoise.randomState = event.eventSeed * 0x9E3779B97F4A7C15ULL + 0x517CC1B727220A95ULL;
    const auto [leftPanGain, rightPanGain] = computeConstantPowerStereoGains(safeStereoPan);
    const double randomTimbreJitter = 0.91 + 0.18 * nextUniformRandomUnit(voice.voiceNoise);
    voice.useSmoothCosineAttack = event.isFootstepContact;

    if (event.isFootstepContact) {
        // Human rolling footstep: soft knee/ankle-cushioned weight swell (22..36 ms rise, zero wooden stomp slap)
        // where 85..95% of the audible character emerges from the surface material shifting beneath the boot.
        const double wetDamping = 1.0 - 0.55 * splashStrength;
        const double thumpWeight = isToeRoll ? 0.16 : (0.68 - 0.24 * porosity) * (0.45 + 0.55 * wetDamping);
        const double thumpDecayPerSecond = 18.0 + 10.0 * compactnessIndex;
        voice.lowThumpAttackSeconds = static_cast<float>(isToeRoll ? 0.028 : (0.022 + 0.014 * porosity));
        voice.lowThumpEnvelope = static_cast<float>(impulseEnergyGain * thumpWeight);
        voice.lowThumpDecayPerSample =
            static_cast<float>(std::exp(-thumpDecayPerSecond / static_cast<double>(safeSampleRate)));
        voice.lowThumpStartCutoffHertz =
            static_cast<float>(std::clamp((118.0 - 30.0 * porosity) * randomTimbreJitter, 55.0, 155.0));
        voice.lowThumpEndCutoffHertz =
            static_cast<float>(std::clamp(static_cast<double>(voice.lowThumpStartCutoffHertz) * 0.52, 42.0, 88.0));
        voice.lowThumpSweepRatePerSecond = 15.0f;

        voice.strikeAttackSeconds = static_cast<float>(0.016 + 0.018 * porosity);
        voice.midStrikeEnvelope =
            static_cast<float>(impulseEnergyGain * (isToeRoll ? 0.08 : 0.24) * (0.15 + 0.85 * compactnessIndex) *
                               wetDamping * airHighTransmission);
        voice.midStrikeDecayPerSample =
            static_cast<float>(std::exp(-(28.0 + 22.0 * compactnessIndex) / static_cast<double>(safeSampleRate)));
        voice.midStrikeCutoffHertz =
            static_cast<float>(std::clamp((260.0 + 360.0 * compactnessIndex) * randomTimbreJitter, 180.0, 900.0));

        voice.upperCrackEnvelope = static_cast<float>(impulseEnergyGain * (isToeRoll ? 0.05 : 0.14) * compactnessIndex *
                                                      compactnessIndex * wetDamping * airHighTransmission);
        voice.upperCrackDecayPerSample = static_cast<float>(std::exp(-52.0 / static_cast<double>(safeSampleRate)));
        voice.upperCrackCutoffHertz =
            static_cast<float>(std::clamp((1'050.0 + 1'350.0 * compactnessIndex) * randomTimbreJitter, 700.0, 3'200.0));

        // Material-dominant Cook (1997) PhISM rolling sole shear & substrate grain shift.
        voice.granularDurationSeconds =
            static_cast<float>(isToeRoll ? (0.115 + 0.065 * porosity) : (0.145 + 0.115 * porosity));
        const double materialCrunchScale = isToeRoll ? (0.68 + 1.15 * porosity) : (0.72 + 1.75 * porosity);
        voice.granularBaseGain = static_cast<float>(impulseEnergyGain * materialCrunchScale * 0.96 *
                                                    (1.0 - 0.55 * splashStrength) * airHighTransmission);
        voice.granularHighGain =
            static_cast<float>(impulseEnergyGain * (0.44 + 1.45 * porosity) * (isToeRoll ? 0.65 : 0.82) *
                               (1.0 - 0.60 * splashStrength) * airHighTransmission);
        voice.granularLowCutoffHertz = static_cast<float>(
            std::clamp((460.0 + 480.0 * (1.0 - 0.35 * porosity)) * randomTimbreJitter, 280.0, 1'400.0));
        voice.granularHighCutoffHertz = static_cast<float>(
            std::clamp((1'850.0 + 1'550.0 * (0.35 + 0.65 * stiffnessIndex)) * randomTimbreJitter, 1'100.0, 4'200.0));
        voice.grainImpulseRatePerSecond = static_cast<float>(120.0 + 540.0 * porosity);
        voice.voiceWarmthCutoffHertz = static_cast<float>(std::clamp(
            (2'600.0 + 1'600.0 * (0.4 + 0.6 * porosity)) * (0.55 + 0.45 * airHighTransmission), 1'800.0, 4'800.0));
    } else {
        // Pure single physical solid contact (Hertz 1882; Akay & Hodgson 1978; van den Doel, Kry & Pai 2001):
        // rounded rough-mineral Hertzian contact pulse, matte constant-Q mineral modes (Q ~= 5..9, no glassy or
        // magnet-on-glass ping), mass-scaled deep bedrock weight, and instant-decay asperity graze.
        const double highBrightnessScale = 1.0 - 0.42 * seismicMassCoupling;
        voice.hertzContactDurationSeconds = static_cast<float>(hertzContactSeconds);
        const double acousticDiffractionSeconds =
            (0.55 * 2.0 * std::numbers::pi * safeRadiusMeters) / (343.0 * safeDoppler);
        voice.accelerationPulseDurationSeconds = static_cast<float>(
            std::clamp(std::max(hertzContactSeconds * 1.45, acousticDiffractionSeconds), 0.00080, 0.016));
        voice.accelerationPulseGain =
            static_cast<float>(impulseEnergyGain * (0.20 + 0.24 * compactnessIndex) * highBrightnessScale *
                               (1.0 - 0.25 * moisture) * airHighTransmission);

        // Mass-scaled over-damped lowpass seismic ground punch: negligible on pebbles (<0.15 kg), substantial deep
        // broadband bedrock weight on >=2 kg rocks decaying cleanly into open-air silence before the heavy rebound.
        const double thumpWeight = (0.06 + 1.85 * seismicMassCoupling) * (0.80 + 0.50 * porosity);
        const double thumpDecayPerSecond =
            std::clamp(132.0 - 94.0 * seismicMassCoupling - 22.0 * porosity, 24.0, 145.0);
        voice.lowThumpAttackSeconds =
            static_cast<float>(std::clamp(hertzContactSeconds * 1.8 + 0.0020 * seismicMassCoupling, 0.0006, 0.010));
        voice.lowThumpEnvelope = static_cast<float>(impulseEnergyGain * thumpWeight);
        voice.lowThumpDecayPerSample =
            static_cast<float>(std::exp(-thumpDecayPerSecond / static_cast<double>(safeSampleRate)));
        voice.lowThumpStartCutoffHertz = static_cast<float>(std::clamp(
            (310.0 - 75.0 * seismicMassCoupling) * std::pow(0.06 / std::clamp(safeRadiusMeters, 0.018, 0.60), 0.14) *
                randomTimbreJitter * safeDoppler,
            95.0, 390.0));
        voice.lowThumpEndCutoffHertz = static_cast<float>(std::clamp(
            static_cast<double>(voice.lowThumpStartCutoffHertz) * (0.48 + 0.12 * (1.0 - seismicMassCoupling)), 58.0,
            210.0));
        voice.lowThumpSweepRatePerSecond =
            static_cast<float>(std::clamp(86.0 - 46.0 * seismicMassCoupling, 20.0, 90.0));
        voice.lowThumpLowpassMix = static_cast<float>(std::clamp(0.12 + 0.68 * seismicMassCoupling, 0.0, 0.80));

        // Subtle heavily radiation-damped elastic half-space downward recoil anchor (~1 cycle, zero drum tone):
        // reinforces the broadband white-driven lowpass ground punch with real physical mass onset.
        const double heavySeismicWeight = seismicMassCoupling * seismicMassCoupling;
        const double seismicRecoilDecayPerSecond =
            std::clamp(98.0 - 42.0 * seismicMassCoupling - 10.0 * porosity, 42.0, 115.0);
        voice.seismicRecoilEnvelope = static_cast<float>(impulseEnergyGain * 0.22 * heavySeismicWeight);
        voice.seismicRecoilDecayPerSample =
            static_cast<float>(std::exp(-seismicRecoilDecayPerSecond / static_cast<double>(safeSampleRate)));
        voice.seismicRecoilStartFrequencyHertz =
            static_cast<float>(std::clamp((148.0 / std::pow(std::clamp(safeMassKilograms / 2.2, 0.25, 30.0), 0.22)) *
                                              randomTimbreJitter * safeDoppler,
                                          52.0, 210.0));
        voice.seismicRecoilEndFrequencyHertz = static_cast<float>(
            std::clamp(static_cast<double>(voice.seismicRecoilStartFrequencyHertz) * 0.45, 32.0, 105.0));

        // Rounded matte broadband rock-body smack & crisp mineral edge (replaces glassy magnet-snap spike).
        const double midDecayPerSecond =
            isSmallFragment
                ? (165.0 + 95.0 * compactnessIndex)
                : (std::clamp(36.0 + 72.0 * compactnessIndex * (1.0 - 0.38 * seismicMassCoupling), 30.0, 125.0));
        const double upperDecayPerSecond =
            isSmallFragment ? (230.0 + 130.0 * compactnessIndex) : (95.0 + 165.0 * compactnessIndex);
        voice.strikeAttackSeconds = static_cast<float>(std::clamp(hertzContactSeconds * 1.15, 0.00050, 0.0075));
        voice.midStrikeEnvelope = static_cast<float>(impulseEnergyGain * (isSmallFragment ? 0.85 : 1.75) *
                                                     (0.38 + 0.82 * compactnessIndex) * airHighTransmission);
        voice.midStrikeDecayPerSample =
            static_cast<float>(std::exp(-midDecayPerSecond / static_cast<double>(safeSampleRate)));
        voice.midStrikeCutoffHertz = static_cast<float>(std::clamp(
            ((isSmallFragment ? 880.0 : 280.0) + 580.0 * compactnessIndex) * (1.0 - 0.38 * seismicMassCoupling) *
                std::pow(0.08 / std::clamp(safeRadiusMeters, 0.02, 0.60), 0.14) * randomTimbreJitter * safeDoppler,
            195.0, 2'800.0));

        voice.upperCrackEnvelope =
            static_cast<float>(impulseEnergyGain * 1.08 * highBrightnessScale * (0.12 + 0.88 * compactnessIndex) *
                               (1.0 - 0.30 * moisture) * airHighTransmission);
        voice.upperCrackDecayPerSample =
            static_cast<float>(std::exp(-upperDecayPerSecond / static_cast<double>(safeSampleRate)));
        voice.upperCrackCutoffHertz =
            static_cast<float>(std::clamp(((isSmallFragment ? 2'550.0 : 1'850.0) + 2'300.0 * compactnessIndex) *
                                              (1.0 - 0.18 * seismicMassCoupling) * randomTimbreJitter * safeDoppler,
                                          1'000.0, 6'800.0));

        // 16 Hertz-driven matte rock modes: 6 heavily half-space radiation-damped bedrock contact modes + 10 coarse
        // mineral projectile modes (Q ~= 5..9 so stone sounds earthy and solid, never like glass or magnets).
        std::uint32_t resonatorCount = 0U;
        if (compactnessIndex > 0.25) {
            const double modalActivation = std::clamp((compactnessIndex - 0.25) / 0.75, 0.0, 1.0);
            const double patchBaseHertz =
                std::clamp((waveSpeedMetersPerSecond / (28.0 * std::max(safeRadiusMeters, 0.16))) *
                               (1.0 - 0.34 * seismicMassCoupling) * safeDoppler * randomTimbreJitter,
                           150.0, 760.0);
            const double patchQualityFactor =
                std::clamp(2.0 + 1.8 * compactnessIndex * (1.0 - 0.35 * moisture), 1.6, 4.0);
            const double patchRadiationBasePerSecond =
                (145.0 - 45.0 * seismicMassCoupling) + 150.0 * (1.0 - compactnessIndex) + 80.0 * moisture;
            const double patchMixScale = impulseEnergyGain * (0.52 + 0.34 * seismicMassCoupling) * modalActivation *
                                         (isSmallFragment ? 0.55 : 1.0);

            for (std::size_t modeIndex = 0U; modeIndex < contactPatchModalCount; ++modeIndex) {
                const double modeDetune = 0.86 + 0.28 * nextUniformRandomUnit(voice.voiceNoise);
                const double modeFrequencyHertz =
                    patchBaseHertz * contactPatchModalFrequencyRatios[modeIndex] * modeDetune;
                if (modeFrequencyHertz > 0.44 * static_cast<double>(safeSampleRate)) {
                    continue;
                }
                const double modeDecayPerSecond =
                    (std::numbers::pi * modeFrequencyHertz / patchQualityFactor) + patchRadiationBasePerSecond;
                const double dampingPerSample = std::exp(-modeDecayPerSecond / static_cast<double>(safeSampleRate));
                const double angularStep =
                    (2.0 * std::numbers::pi * modeFrequencyHertz) / static_cast<double>(safeSampleRate);
                const double highRollOff = std::pow(airHighTransmission, 0.20 + 0.12 * static_cast<double>(modeIndex));
                voice.resonators[resonatorCount++] = DampedModalResonator{
                    .realState = 0.0f,
                    .imaginaryState = 0.0f,
                    .rotationCosineDamped = static_cast<float>(dampingPerSample * std::cos(angularStep)),
                    .rotationSineDamped = static_cast<float>(dampingPerSample * std::sin(angularStep)),
                    .amplitudeGain =
                        static_cast<float>(patchMixScale * contactPatchModalRelativeAmplitudes[modeIndex] *
                                           highRollOff * (0.70 + 0.60 * nextUniformRandomUnit(voice.voiceNoise))),
                    .excitationPolarity = (modeIndex & 1U) == 0U ? 1.0f : -1.0f,
                };
            }

            const double facetOrientationShift = 0.84 + 0.32 * nextUniformRandomUnit(voice.voiceNoise);
            const double massPitchScale = std::pow(std::clamp(safeMassKilograms / 0.10, 0.4, 300.0), 0.16);
            const double bodyBaseHertz =
                std::clamp((waveSpeedMetersPerSecond / (36.0 * safeRadiusMeters * massPitchScale)) * safeDoppler *
                               facetOrientationShift,
                           320.0, 1'650.0);
            const double bodyQualityFactor =
                std::clamp(4.5 + 5.2 * compactnessIndex * compactnessIndex * (1.0 - 0.40 * moisture), 4.0, 9.8);
            const double bodyRadiationBasePerSecond = 115.0 + 165.0 * (1.0 - compactnessIndex) + 85.0 * moisture;
            const double bodyMixScale =
                impulseEnergyGain * (isSmallFragment ? 1.05 : (0.98 * highBrightnessScale)) * modalActivation;

            for (std::size_t modeIndex = 0U; modeIndex < solidBodyModalCount; ++modeIndex) {
                const double modeDetune = 0.88 + 0.24 * nextUniformRandomUnit(voice.voiceNoise);
                const double modeFrequencyHertz = bodyBaseHertz * solidBodyModalFrequencyRatios[modeIndex] * modeDetune;
                if (modeFrequencyHertz > 0.44 * static_cast<double>(safeSampleRate)) {
                    continue;
                }
                const double modeDecayPerSecond =
                    (std::numbers::pi * modeFrequencyHertz / bodyQualityFactor) + bodyRadiationBasePerSecond;
                const double dampingPerSample = std::exp(-modeDecayPerSecond / static_cast<double>(safeSampleRate));
                const double angularStep =
                    (2.0 * std::numbers::pi * modeFrequencyHertz) / static_cast<double>(safeSampleRate);
                const double highRollOff = std::pow(airHighTransmission, 0.22 + 0.10 * static_cast<double>(modeIndex));
                voice.resonators[resonatorCount++] = DampedModalResonator{
                    .realState = 0.0f,
                    .imaginaryState = 0.0f,
                    .rotationCosineDamped = static_cast<float>(dampingPerSample * std::cos(angularStep)),
                    .rotationSineDamped = static_cast<float>(dampingPerSample * std::sin(angularStep)),
                    .amplitudeGain =
                        static_cast<float>(bodyMixScale * solidBodyModalRelativeAmplitudes[modeIndex] * highRollOff *
                                           (0.68 + 0.64 * nextUniformRandomUnit(voice.voiceNoise))),
                    .excitationPolarity = ((modeIndex + 1U) & 1U) == 0U ? 1.0f : -1.0f,
                };
            }
        }
        voice.activeResonatorCount = resonatorCount;

        // Instant-onset, exponentially decaying mineral asperity crush & brief oblique contact graze (zero delayed
        // room-slap puff).
        voice.useExponentialGranularDecay = true;
        if (!isSmallFragment) {
            voice.granularDurationSeconds = static_cast<float>(0.036 + 0.030 * seismicMassCoupling + 0.064 * porosity);
            voice.granularDecayPerSecond =
                static_cast<float>(32.0 + 66.0 * compactnessIndex * (1.0 - 0.34 * seismicMassCoupling));
            voice.granularBaseGain =
                static_cast<float>(impulseEnergyGain * (0.56 + 0.46 * porosity) * airHighTransmission);
            voice.granularHighGain = static_cast<float>(impulseEnergyGain * (0.30 + 0.30 * porosity) *
                                                        highBrightnessScale * airHighTransmission);
            voice.granularLowCutoffHertz =
                static_cast<float>(std::clamp((640.0 + 780.0 * compactnessIndex) * (1.0 - 0.28 * seismicMassCoupling) *
                                                  randomTimbreJitter * safeDoppler,
                                              340.0, 2'600.0));
            voice.granularHighCutoffHertz =
                static_cast<float>(std::clamp((2'100.0 + 2'500.0 * compactnessIndex) *
                                                  (1.0 - 0.20 * seismicMassCoupling) * randomTimbreJitter * safeDoppler,
                                              1'100.0, 6'800.0));
            voice.grainImpulseRatePerSecond = static_cast<float>(340.0 + 420.0 * compactnessIndex + 300.0 * porosity);
        }
        // Matte natural-stone open-air bandwidth (rolls off glassy 9..16 kHz hiss while keeping crisp outdoor rock).
        voice.voiceWarmthCutoffHertz =
            static_cast<float>(std::clamp((2'600.0 + (6'200.0 - 2'200.0 * seismicMassCoupling) * compactnessIndex) *
                                              safeDoppler * (0.22 + 0.78 * airHighTransmission),
                                          1'500.0, 9'200.0));
    }
    voice.granularRemainingSeconds = voice.granularDurationSeconds;

    // Layer 5: Sweeping shallow-fluid splash slosh & water-parting sound + subtle secondary Minnaert bubbles.
    if (splashStrength > 0.08 && !isSmallFragment) {
        voice.splashDurationSeconds =
            static_cast<float>(event.isFootstepContact ? (isToeRoll ? 0.145 : (0.185 + 0.065 * splashStrength)) : 0.22);
        voice.splashRemainingSeconds = voice.splashDurationSeconds;
        voice.splashGain =
            static_cast<float>(impulseEnergyGain * splashStrength *
                               (event.isFootstepContact ? (isToeRoll ? 0.68 : 1.05) : 1.15) * airHighTransmission);
        voice.splashStartCutoffHertz = static_cast<float>((isToeRoll ? 480.0 : 320.0) * safeDoppler);
        voice.splashEndCutoffHertz =
            static_cast<float>(std::clamp((isToeRoll ? 2'100.0 : 1'750.0) * safeDoppler, 800.0, 4'800.0));

        if (optionalFluidState != nullptr && !isToeRoll) {
            const std::uint32_t splashBubbleCount = static_cast<std::uint32_t>(2.0 + 4.0 * splashStrength);
            const double ambientPressurePascals =
                std::max(safePressureScale, 0.01) * standardAtmosphericPressurePascals;
            for (std::uint32_t bubbleIndex = 0U; bubbleIndex < splashBubbleCount; ++bubbleIndex) {
                const double radiusMeters =
                    minimumBubbleRadiusMeters +
                    (0.0040 - minimumBubbleRadiusMeters) * std::pow(nextUniformRandomUnit(voice.voiceNoise), 1.7);
                const double splashAmplitude =
                    impulseEnergyGain * splashStrength * (0.038 + 0.045 * nextUniformRandomUnit(voice.voiceNoise));
                const double bubblePan =
                    std::clamp(safeStereoPan + (nextUniformRandomUnit(voice.voiceNoise) * 2.0 - 1.0) * 0.30, -1.0, 1.0);
                spawnMinnaertBubbleVoice(*optionalFluidState, radiusMeters, ambientPressurePascals,
                                         referenceLiquidDensityKilogramsPerCubicMeter, splashAmplitude, bubblePan,
                                         safeSampleRate);
            }
        }
    }

    voice.leftGain = leftPanGain;
    voice.rightGain = rightPanGain;
    const double solidThumpDecayPerSecond =
        std::clamp(132.0 - 94.0 * seismicMassCoupling - 22.0 * porosity, 24.0, 145.0);
    const double thumpTailSeconds =
        event.isFootstepContact ? 0.28 : (isSmallFragment ? 0.055 : (4.2 / solidThumpDecayPerSecond));
    const double totalDurationSeconds =
        std::max({thumpTailSeconds, static_cast<double>(voice.granularDurationSeconds) + 0.025,
                  static_cast<double>(voice.splashDurationSeconds) + 0.06});
    voice.remainingSeconds = static_cast<float>(std::clamp(totalDurationSeconds, 0.045, 0.55));
    voice.active = true;
}

StereoAudioSample synthesizeModalImpactsAndStepsSample(ModalImpactAndFootstepState& state,
                                                       TurbulentFluidState* optionalFluidState,
                                                       const ProceduralAudioSceneParameters& parameters,
                                                       float sampleRateHertz) noexcept {
    const float safeSampleRate = std::isfinite(sampleRateHertz) ? std::max(sampleRateHertz, 8'000.0f) : 48'000.0f;
    const float sampleDeltaSeconds = 1.0f / safeSampleRate;

    // Relaxed, swaying adult bipedal walking cadence (~1.25 Hz slow stroll, ~1.65 Hz standard exploration walk,
    // ~2.55 Hz sprint) with smooth continuous weight transfer and soft toe push-off material friction.
    if (parameters.listenerGrounded && !parameters.listenerFlying &&
        std::isfinite(parameters.groundedStrideSpeedMetersPerSecond) &&
        parameters.groundedStrideSpeedMetersPerSecond >= minimumStrideSpeedMetersPerSecond) {
        const double strideSpeed = std::min(parameters.groundedStrideSpeedMetersPerSecond, 12.0);
        const double stepsPerSecond = std::clamp(0.95 + 0.155 * strideSpeed, 1.05, 2.75);
        state.stridePhaseAccumulator += stepsPerSecond * static_cast<double>(sampleDeltaSeconds);
        if (state.stridePhaseAccumulator >= 1.0) {
            state.stridePhaseAccumulator -= 1.0;
            const bool rightFoot = state.nextFootIsRight;
            state.nextFootIsRight = !state.nextFootIsRight;
            const double footPan = rightFoot ? 0.12 : -0.12;
            const double footAsymmetry = rightFoot ? 1.03 : 0.96;
            const std::uint64_t stepSeed = ++state.stepSequenceCounter;
            const SolidImpactEvent heelEvent =
                buildSubstrateStepEvent(parameters, strideSpeed, footAsymmetry, footPan, false, stepSeed);
            triggerModalSolidImpact(state, optionalFluidState, heelEvent, parameters.atmosphericPressureScale,
                                    safeSampleRate);

            // Schedule gentle rolling ball-of-foot / toe push-off friction ~150 ms later (~25% of step interval).
            state.hasPendingToePushOff = true;
            state.pendingToePushOffDelaySeconds = std::clamp(0.25 / stepsPerSecond, 0.095, 0.175);
            state.pendingToePushOffEvent = buildSubstrateStepEvent(parameters, strideSpeed, 0.55 * footAsymmetry,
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

        // 0. Hertz (1882) elastic contact force pulse & Akay & Hodgson (1978) zero-mean acceleration-noise crack.
        float hertzForceDrive = 0.0f;
        float accelerationPulseSample = 0.0f;
        if (!voice.isFootstepContact) {
            const float contactMidpointTime = voice.elapsedSeconds + 0.5f * sampleDeltaSeconds;
            if (contactMidpointTime < voice.hertzContactDurationSeconds) {
                const float contactPhase = contactMidpointTime / std::max(voice.hertzContactDurationSeconds, 1.0e-5f);
                const float sineContact = std::max(std::sin(std::numbers::pi_v<float> * contactPhase), 0.0f);
                const float hertzPulse = sineContact * std::sqrt(sineContact);
                // Integral_0^1 sin^(3/2)(pi * u) du ~= 0.5560 keeps low-frequency mode drive sample-rate invariant.
                hertzForceDrive =
                    (sampleDeltaSeconds / (0.5560f * std::max(voice.hertzContactDurationSeconds, 1.0e-5f))) *
                    hertzPulse;
            }
            if (voice.accelerationPulseGain > 0.0f && contactMidpointTime < voice.accelerationPulseDurationSeconds) {
                const float pulsePhase =
                    contactMidpointTime / std::max(voice.accelerationPulseDurationSeconds, 1.0e-5f);
                const float sinePulse = std::max(std::sin(std::numbers::pi_v<float> * pulsePhase), 0.0f);
                accelerationPulseSample = std::sqrt(sinePulse) * std::cos(std::numbers::pi_v<float> * pulsePhase) *
                                          voice.accelerationPulseGain;
            }
        }

        // 1. Critically damped zero-mean broadband ground weight swell (cosine rise on footsteps for cushioned roll).
        const float rawThumpProgress =
            std::clamp(voice.elapsedSeconds / std::max(voice.lowThumpAttackSeconds, 1.0e-4f), 0.0f, 1.0f);
        const float thumpAttackGain = voice.useSmoothCosineAttack
                                          ? (0.5f - 0.5f * std::cos(std::numbers::pi_v<float> * rawThumpProgress))
                                          : rawThumpProgress;
        const float sweepDecay = std::exp(-voice.elapsedSeconds * voice.lowThumpSweepRatePerSecond);
        const float thumpCutoff =
            voice.lowThumpEndCutoffHertz + (voice.lowThumpStartCutoffHertz - voice.lowThumpEndCutoffHertz) * sweepDecay;
        const float thumpNoiseSource =
            voice.lowThumpLowpassMix > 0.20f ? (white * 0.92f + pink * 0.48f) : (pink * 1.15f + white * 0.32f);
        const float thumpDrive = thumpNoiseSource * voice.lowThumpEnvelope * thumpAttackGain;
        const auto lowThumpOutputs =
            stepStateVariableFilter(voice.lowThumpFilter, thumpDrive, thumpCutoff,
                                    voice.lowThumpLowpassMix > 0.20f ? 0.54f : 0.68f, safeSampleRate);
        float seismicRecoilSample = 0.0f;
        if (voice.seismicRecoilEnvelope > 1.0e-5f) {
            const float recoilFrequency =
                voice.seismicRecoilEndFrequencyHertz +
                (voice.seismicRecoilStartFrequencyHertz - voice.seismicRecoilEndFrequencyHertz) * sweepDecay;
            voice.seismicRecoilPhaseRadians +=
                (2.0f * std::numbers::pi_v<float> * recoilFrequency) * sampleDeltaSeconds;
            // Smooth 2.5 ms linear ramp times sin(phase) gives O(t^2) click-free onset while preserving heavy weight
            // push.
            const float recoilAttack = std::clamp(voice.elapsedSeconds / 0.0025f, 0.0f, 1.0f);
            seismicRecoilSample =
                std::sin(voice.seismicRecoilPhaseRadians) * voice.seismicRecoilEnvelope * recoilAttack;
            voice.seismicRecoilEnvelope *= voice.seismicRecoilDecayPerSample;
        }
        const float lowThumpSample = lowThumpOutputs.bandpass * (1.0f - voice.lowThumpLowpassMix) * 2.15f +
                                     lowThumpOutputs.lowpass * voice.lowThumpLowpassMix * 2.55f + seismicRecoilSample;
        voice.lowThumpEnvelope *= voice.lowThumpDecayPerSample;

        // 2. Broadband contact body & surface strike.
        const float rawStrikeProgress =
            std::clamp(voice.elapsedSeconds / std::max(voice.strikeAttackSeconds, 1.0e-4f), 0.0f, 1.0f);
        const float strikeAttackGain = voice.useSmoothCosineAttack
                                           ? (0.5f - 0.5f * std::cos(std::numbers::pi_v<float> * rawStrikeProgress))
                                           : rawStrikeProgress;
        const float midStrikeSample =
            stepStateVariableFilter(voice.midStrikeFilter,
                                    (pink * 0.58f + white * 0.52f) * voice.midStrikeEnvelope * strikeAttackGain,
                                    voice.midStrikeCutoffHertz, 0.80f, safeSampleRate)
                .bandpass;
        const float upperCrackSample =
            stepStateVariableFilter(voice.upperCrackFilter, white * voice.upperCrackEnvelope * strikeAttackGain,
                                    voice.upperCrackCutoffHertz, 0.78f, safeSampleRate)
                .bandpass;
        voice.midStrikeEnvelope *= voice.midStrikeDecayPerSample;
        voice.upperCrackEnvelope *= voice.upperCrackDecayPerSample;

        // 3. Hertz-driven constant-Q mineral modes (solid impacts only, zero ringing on footsteps).
        float modalSum = 0.0f;
        const float asperityModulation = 0.78f + 0.36f * white;
        for (std::uint32_t modeIndex = 0U; modeIndex < voice.activeResonatorCount; ++modeIndex) {
            DampedModalResonator& mode = voice.resonators[modeIndex];
            const float nextReal =
                mode.realState * mode.rotationCosineDamped - mode.imaginaryState * mode.rotationSineDamped;
            float nextImaginary =
                mode.realState * mode.rotationSineDamped + mode.imaginaryState * mode.rotationCosineDamped;
            if (hertzForceDrive > 0.0f) {
                nextImaginary += hertzForceDrive * mode.excitationPolarity * asperityModulation;
            }
            mode.realState = nextReal;
            mode.imaginaryState = nextImaginary;
            modalSum += nextReal * mode.amplitudeGain;
        }

        // 4. Cook (1997) PhISM stochastic rolling material crunch (footsteps) or instant-decay asperity graze
        // (impacts).
        float granularSample = 0.0f;
        if (voice.granularRemainingSeconds > 0.0f) {
            const float progress =
                1.0f - (voice.granularRemainingSeconds / std::max(voice.granularDurationSeconds, 1.0e-4f));
            const float clampedProgress = std::clamp(progress, 0.0f, 1.0f);
            float granularEnvelope = 0.0f;
            if (voice.useExponentialGranularDecay) {
                granularEnvelope =
                    std::exp(-voice.elapsedSeconds * voice.granularDecayPerSecond) * (1.0f - clampedProgress);
            } else {
                // Clamp sin(pi_v * progress) >= 0 because IEEE-754 float pi_v slightly exceeds pi, making sin(pi_v) <
                // 0.
                const float sineArch = std::max(std::sin(std::numbers::pi_v<float> * clampedProgress), 0.0f);
                granularEnvelope = voice.useSmoothCosineAttack ? (sineArch * std::sqrt(sineArch)) : sineArch;
            }
            voice.grainImpulseAccumulator += voice.grainImpulseRatePerSecond * sampleDeltaSeconds;

            float grainImpulse = 0.0f;
            if (voice.grainImpulseAccumulator >= 1.0f) {
                voice.grainImpulseAccumulator -= std::floor(voice.grainImpulseAccumulator);
                const float grainAmplitude =
                    0.35f + 1.35f * static_cast<float>(nextUniformRandomUnit(voice.voiceNoise));
                grainImpulse = nextWhiteNoiseSample(voice.voiceNoise) * grainAmplitude;
            }
            const float grainDriveLow = (pink * 0.36f + grainImpulse * 0.90f) * granularEnvelope;
            const float grainDriveHigh = (white * 0.20f + grainImpulse * 1.15f) * granularEnvelope;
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

        // 5. Sweeping broadband shallow-fluid splash slosh & water-parting sound.
        float splashSample = 0.0f;
        if (voice.splashRemainingSeconds > 0.0f) {
            const float progress =
                1.0f - (voice.splashRemainingSeconds / std::max(voice.splashDurationSeconds, 1.0e-4f));
            const float clampedProgress = std::clamp(progress, 0.0f, 1.0f);
            const float splashEnvelope =
                std::max(std::sin(std::numbers::pi_v<float> * std::pow(clampedProgress, 0.78f)), 0.0f) *
                (1.0f - 0.25f * clampedProgress);
            const float sweepCutoff = voice.splashStartCutoffHertz +
                                      (voice.splashEndCutoffHertz - voice.splashStartCutoffHertz) * clampedProgress;
            const float sloshDrive = (pink * 0.58f + white * 0.42f) * splashEnvelope * voice.splashGain;
            const auto splashFilterOutputs =
                stepStateVariableFilter(voice.splashSloshFilter, sloshDrive, sweepCutoff, 0.92f, safeSampleRate);
            splashSample = splashFilterOutputs.bandpass * 0.90f + splashFilterOutputs.highpass * 0.20f;
            voice.splashRemainingSeconds -= sampleDeltaSeconds;
        }

        const float rawMonoSample = (accelerationPulseSample + lowThumpSample + midStrikeSample + upperCrackSample +
                                     modalSum + granularSample + splashSample) *
                                    1.55f;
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
