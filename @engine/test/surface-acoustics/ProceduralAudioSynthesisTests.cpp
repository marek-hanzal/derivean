// Cohesive CPU verification and reference WAV export suite for #721 composite procedural physical audio: Radix-2 FFT
// spectral gates, Minnaert bubble physics, modal impacts, footsteps, rolling shock waves, Auto-RT60 FDN, vacuum
// silence, in-place silence reset, and bitwise replay determinism (1043 lines).
#include "surface-acoustics/SurfaceAcousticsAndAudioTests.hpp"

#include "procedural-audio/constant/ProceduralAudioConstants.hpp"
#include "procedural-audio/fn/AudioSignalPrimitives.hpp"
#include "procedural-audio/fn/EvaluateBallisticSubDebrisImpacts.hpp"
#include "procedural-audio/fn/RenderCompositeProceduralAudio.hpp"
#include "procedural-audio/fn/SynthesizeTurbulentFluid.hpp"
#include "procedural-audio/fn/WriteWaveformAudioFile.hpp"
#include "surface-acoustics/fn/EvaluateAcousticDoppler.hpp"
#include "surface-acoustics/fn/EvaluateAcousticRayTracing.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace proceduralAudio;
using namespace surfaceAcoustics;
using namespace surfaceOcclusion;

struct SignalQualityMetrics {
    bool allFinite = true;
    double peakAmplitude = 0.0;
    double rootMeanSquare = 0.0;
    double directCurrentOffset = 0.0;
    double crestFactor = 0.0;
    double spectralCentroidHertz = 0.0;
    double lowBandEnergyRatio = 0.0;
    double midBandEnergyRatio = 0.0;
    double highBandEnergyRatio = 0.0;
    double peakFrequencyHertz = 0.0;
    double spectralFlatness = 0.0;
    double maximumSingleBinEnergyRatio = 0.0;
};

[[nodiscard]] double computeRootMeanSquareSlice(std::span<const float> stereoSamples, std::size_t startFrame,
                                                std::size_t endFrame) noexcept {
    const std::size_t totalFrames = stereoSamples.size() / audioStereoChannelCount;
    const std::size_t clampedStart = std::min(startFrame, totalFrames);
    const std::size_t clampedEnd = std::min(endFrame, totalFrames);
    if (clampedEnd <= clampedStart) {
        return 0.0;
    }
    double sumSquares = 0.0;
    for (std::size_t frameIndex = clampedStart; frameIndex < clampedEnd; ++frameIndex) {
        const double mono = 0.5 * (static_cast<double>(stereoSamples[frameIndex * 2U]) +
                                   static_cast<double>(stereoSamples[frameIndex * 2U + 1U]));
        sumSquares += mono * mono;
    }
    return std::sqrt(sumSquares / static_cast<double>(clampedEnd - clampedStart));
}

void renderScheduledImpactSequence(const SolidImpactEvent& primaryEvent,
                                   std::span<const ScheduledSolidImpactEvent> scheduledEvents,
                                   std::span<float> stereoOutputBuffer, std::uint32_t sampleRateHertz,
                                   std::uint64_t seed) {
    const std::size_t totalFrames = stereoOutputBuffer.size() / audioStereoChannelCount;
    CompositeProceduralAudioState audioState{};
    initializeCompositeProceduralAudioState(audioState, sampleRateHertz, seed);
    ProceduralAudioSceneParameters openPlainScene{};
    triggerCompositeSolidImpactEvent(audioState, primaryEvent, 1.0);
    std::size_t cursorFrame = 0U;
    for (const ScheduledSolidImpactEvent& scheduled : scheduledEvents) {
        const auto targetFrame = std::min<std::size_t>(
            static_cast<std::size_t>(scheduled.arrivalTimeOffsetSeconds * static_cast<double>(sampleRateHertz)),
            totalFrames);
        if (targetFrame > cursorFrame) {
            renderCompositeProceduralAudioBlock(
                audioState, openPlainScene,
                stereoOutputBuffer.subspan(cursorFrame * 2U, (targetFrame - cursorFrame) * 2U),
                targetFrame - cursorFrame);
            cursorFrame = targetFrame;
        }
        triggerCompositeSolidImpactEvent(audioState, scheduled.impactEvent, 1.0);
    }
    if (cursorFrame < totalFrames) {
        renderCompositeProceduralAudioBlock(
            audioState, openPlainScene, stereoOutputBuffer.subspan(cursorFrame * 2U, (totalFrames - cursorFrame) * 2U),
            totalFrames - cursorFrame);
    }
}

// Exact iterative Radix-2 Cooley-Tukey Fast Fourier Transform (power-of-two size, zero external dependencies).
void computeRadixTwoFourierTransform(std::vector<double>& realParts, std::vector<double>& imaginaryParts) noexcept {
    const std::size_t sampleCount = realParts.size();
    for (std::size_t index = 1U, bitReversed = 0U; index < sampleCount; ++index) {
        std::size_t bitMask = sampleCount >> 1U;
        for (; (bitReversed & bitMask) != 0U; bitMask >>= 1U) {
            bitReversed ^= bitMask;
        }
        bitReversed ^= bitMask;
        if (index < bitReversed) {
            std::swap(realParts[index], realParts[bitReversed]);
            std::swap(imaginaryParts[index], imaginaryParts[bitReversed]);
        }
    }
    for (std::size_t blockSize = 2U; blockSize <= sampleCount; blockSize <<= 1U) {
        const double angleStep = (-2.0 * std::numbers::pi) / static_cast<double>(blockSize);
        const double stepCosine = std::cos(angleStep);
        const double stepSine = std::sin(angleStep);
        const std::size_t halfBlock = blockSize >> 1U;
        for (std::size_t blockStart = 0U; blockStart < sampleCount; blockStart += blockSize) {
            double twiddleReal = 1.0;
            double twiddleImaginary = 0.0;
            for (std::size_t offset = 0U; offset < halfBlock; ++offset) {
                const std::size_t evenIndex = blockStart + offset;
                const std::size_t oddIndex = evenIndex + halfBlock;
                const double oddReal = realParts[oddIndex] * twiddleReal - imaginaryParts[oddIndex] * twiddleImaginary;
                const double oddImaginary =
                    realParts[oddIndex] * twiddleImaginary + imaginaryParts[oddIndex] * twiddleReal;
                realParts[oddIndex] = realParts[evenIndex] - oddReal;
                imaginaryParts[oddIndex] = imaginaryParts[evenIndex] - oddImaginary;
                realParts[evenIndex] += oddReal;
                imaginaryParts[evenIndex] += oddImaginary;
                const double nextTwiddleReal = twiddleReal * stepCosine - twiddleImaginary * stepSine;
                twiddleImaginary = twiddleReal * stepSine + twiddleImaginary * stepCosine;
                twiddleReal = nextTwiddleReal;
            }
        }
    }
}

// Evaluates time-domain health and exact Hann-windowed Radix-2 FFT band energies across all bins (30 Hz .. Nyquist)
// with full Parseval energy conservation so narrow modal stone resonances are never missed between bins.
[[nodiscard]] SignalQualityMetrics analyzeStereoSignalQuality(std::span<const float> stereoSamples,
                                                              std::uint32_t sampleRateHertz,
                                                              std::size_t analysisStartFrame = 0U,
                                                              std::size_t analysisWindowFrames = 4'096U,
                                                              bool isTransientAtStart = false) {
    SignalQualityMetrics metrics{};
    const std::size_t totalFrames = stereoSamples.size() / audioStereoChannelCount;
    if (totalFrames == 0U) {
        return metrics;
    }

    double sumSquares = 0.0;
    double sumSamples = 0.0;
    for (const float sample : stereoSamples) {
        if (!std::isfinite(sample)) {
            metrics.allFinite = false;
            return metrics;
        }
        const double value = static_cast<double>(sample);
        metrics.peakAmplitude = std::max(metrics.peakAmplitude, std::abs(value));
        sumSquares += value * value;
        sumSamples += value;
    }
    metrics.rootMeanSquare = std::sqrt(sumSquares / static_cast<double>(stereoSamples.size()));
    metrics.directCurrentOffset = std::abs(sumSamples / static_cast<double>(stereoSamples.size()));
    metrics.crestFactor = metrics.rootMeanSquare > 1.0e-9 ? (metrics.peakAmplitude / metrics.rootMeanSquare) : 0.0;

    const std::size_t startFrame = std::min(analysisStartFrame, totalFrames > 1U ? totalFrames - 1U : 0U);
    const std::size_t availableFrames = std::min(analysisWindowFrames, totalFrames - startFrame);
    std::size_t transformSize = 64U;
    while (transformSize * 2U <= availableFrames && transformSize < 8'192U) {
        transformSize *= 2U;
    }
    if (availableFrames < transformSize) {
        return metrics;
    }

    std::vector<double> realParts(transformSize, 0.0);
    std::vector<double> imaginaryParts(transformSize, 0.0);
    for (std::size_t offset = 0U; offset < transformSize; ++offset) {
        const std::size_t frameIndex = startFrame + offset;
        const double mono = 0.5 * (static_cast<double>(stereoSamples[frameIndex * 2U]) +
                                   static_cast<double>(stereoSamples[frameIndex * 2U + 1U]));
        const double windowWeight = isTransientAtStart
                                        ? std::cos((0.5 * std::numbers::pi * static_cast<double>(offset)) /
                                                   static_cast<double>(transformSize - 1U))
                                        : (0.5 - 0.5 * std::cos((2.0 * std::numbers::pi * static_cast<double>(offset)) /
                                                                static_cast<double>(transformSize - 1U)));
        realParts[offset] = mono * windowWeight;
    }
    computeRadixTwoFourierTransform(realParts, imaginaryParts);

    double totalSpectralEnergy = 0.0;
    double weightedFrequencySum = 0.0;
    double lowBandEnergy = 0.0;
    double midBandEnergy = 0.0;
    double highBandEnergy = 0.0;
    double strongestMagnitudeSquared = -1.0;
    double logFlatnessSum = 0.0;
    double linearFlatnessSum = 0.0;
    std::size_t flatnessBinCount = 0U;
    const double binSpacingHertz = static_cast<double>(sampleRateHertz) / static_cast<double>(transformSize);

    for (std::size_t binIndex = 1U; binIndex < transformSize / 2U; ++binIndex) {
        const double frequencyHertz = static_cast<double>(binIndex) * binSpacingHertz;
        if (frequencyHertz < 25.0) {
            continue;
        }
        const double energy =
            realParts[binIndex] * realParts[binIndex] + imaginaryParts[binIndex] * imaginaryParts[binIndex];
        totalSpectralEnergy += energy;
        weightedFrequencySum += frequencyHertz * energy;
        if (energy > strongestMagnitudeSquared) {
            strongestMagnitudeSquared = energy;
            metrics.peakFrequencyHertz = frequencyHertz;
        }
        if (frequencyHertz >= 60.0 && frequencyHertz <= 6'000.0) {
            logFlatnessSum += std::log(std::max(energy, 1.0e-18));
            linearFlatnessSum += energy;
            ++flatnessBinCount;
        }
        if (frequencyHertz < 320.0) {
            lowBandEnergy += energy;
        } else if (frequencyHertz < 3'000.0) {
            midBandEnergy += energy;
        } else {
            highBandEnergy += energy;
        }
    }

    if (totalSpectralEnergy > 1.0e-18) {
        metrics.spectralCentroidHertz = weightedFrequencySum / totalSpectralEnergy;
        metrics.lowBandEnergyRatio = lowBandEnergy / totalSpectralEnergy;
        metrics.midBandEnergyRatio = midBandEnergy / totalSpectralEnergy;
        metrics.highBandEnergyRatio = highBandEnergy / totalSpectralEnergy;
        metrics.maximumSingleBinEnergyRatio = strongestMagnitudeSquared / totalSpectralEnergy;
    }
    if (flatnessBinCount > 0U && linearFlatnessSum > 1.0e-18) {
        const double geometricMean = std::exp(logFlatnessSum / static_cast<double>(flatnessBinCount));
        const double arithmeticMean = linearFlatnessSum / static_cast<double>(flatnessBinCount);
        metrics.spectralFlatness = std::clamp(geometricMean / arithmeticMean, 0.0, 1.0);
    }
    return metrics;
}

[[nodiscard]] double evaluateFlatGroundDistance(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    return pointMeters.y;
}

// Semi-enclosed rough rock grotto (9 m radius spherical chamber with an open entrance arch facing +z so ~15% of rays
// escape to open sky, yielding natural cavern acoustics with RT60 ~1.8..2.6 s rather than an infinite sealed dome).
[[nodiscard]] double evaluateSemiEnclosedStoneCavernDistance(const void* /*context*/, glm::dvec3 pointMeters) noexcept {
    const double sphereCavityDistance = 9.0 - glm::length(pointMeters - glm::dvec3{0.0, 5.5, 0.0});
    const double floorDistance = pointMeters.y;
    const double baseCavern = std::min(sphereCavityDistance, floorDistance);
    // Carve a 7.2 m-wide open arch tunnel (3.6 m radius) along +z so sound leaks naturally out the entrance.
    const double tunnelArchRadius = std::hypot(pointMeters.x, std::max(pointMeters.y - 2.6, 0.0));
    const double entranceMouthCutout = 3.6 - tunnelArchRadius;
    if (pointMeters.z > 2.5) {
        return std::max(baseCavern, entranceMouthCutout);
    }
    return baseCavern;
}

void maybeExportReferenceClip(const std::filesystem::path& exportDirectory, const char* fileName,
                              std::span<const float> stereoSamples, std::uint32_t sampleRateHertz) {
    if (exportDirectory.empty()) {
        return;
    }
    const auto exportOutcome = writeStereoWaveformAudioFile(exportDirectory / fileName, stereoSamples, sampleRateHertz);
    if (!exportOutcome) {
        std::fprintf(stderr, "[WARN] ProceduralAudio reference export failed for %s: %s\n", fileName,
                     exportOutcome.error().c_str());
    }
}

} // namespace

bool checkProceduralPhysicalAudio() {
    constexpr std::uint32_t sampleRateHertz = defaultAudioSampleRateHertz;
    std::filesystem::path referenceExportDirectory{};
    if (const char* environmentDirectory = std::getenv("DERIVEAN_AUDIO_REFERENCE_DIR");
        environmentDirectory != nullptr && environmentDirectory[0] != '\0') {
        referenceExportDirectory = environmentDirectory;
    }

    // 1. Aerodynamic Wind: exposed 14 m/s ridge vs sheltered leeward wind shadow (anti-white-noise spectral gate).
    const std::size_t windFrames = static_cast<std::size_t>(sampleRateHertz) * 2U;
    std::vector<float> exposedWindBuffer(windFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> shelteredWindBuffer(windFrames * audioStereoChannelCount, 0.0f);
    {
        CompositeProceduralAudioState exposedState{};
        initializeCompositeProceduralAudioState(exposedState, sampleRateHertz, 101U);
        ProceduralAudioSceneParameters exposedParameters{};
        exposedParameters.unoccludedWindSpeedMetersPerSecond = 14.0;
        exposedParameters.shelteredWindSpeedMetersPerSecond = 14.0;
        exposedParameters.upwindWindExposureFraction = 1.0;
        renderCompositeProceduralAudioBlock(exposedState, exposedParameters, exposedWindBuffer, windFrames);

        CompositeProceduralAudioState shelteredState{};
        initializeCompositeProceduralAudioState(shelteredState, sampleRateHertz, 101U);
        ProceduralAudioSceneParameters shelteredParameters{};
        shelteredParameters.unoccludedWindSpeedMetersPerSecond = 14.0;
        shelteredParameters.shelteredWindSpeedMetersPerSecond = 1.7;
        shelteredParameters.upwindWindExposureFraction = 0.12;
        renderCompositeProceduralAudioBlock(shelteredState, shelteredParameters, shelteredWindBuffer, windFrames);
    }

    const SignalQualityMetrics exposedWindMetrics =
        analyzeStereoSignalQuality(exposedWindBuffer, sampleRateHertz, sampleRateHertz / 2U, 4'096U);
    const SignalQualityMetrics shelteredWindMetrics =
        analyzeStereoSignalQuality(shelteredWindBuffer, sampleRateHertz, sampleRateHertz / 2U, 4'096U);
    const double windAttenuationDecibels = 20.0 * std::log10(std::max(exposedWindMetrics.rootMeanSquare, 1.0e-7) /
                                                             std::max(shelteredWindMetrics.rootMeanSquare, 1.0e-7));
    if (!exposedWindMetrics.allFinite || !shelteredWindMetrics.allFinite || exposedWindMetrics.peakAmplitude > 0.99 ||
        exposedWindMetrics.directCurrentOffset > 0.015 || windAttenuationDecibels < 6.0 ||
        exposedWindMetrics.highBandEnergyRatio > 0.22 || exposedWindMetrics.lowBandEnergyRatio < 0.15 ||
        exposedWindMetrics.midBandEnergyRatio < 0.30 ||
        !(exposedWindMetrics.spectralCentroidHertz > shelteredWindMetrics.spectralCentroidHertz)) {
        std::fprintf(stderr,
                     "[FAIL] ProceduralAudio wind gate (atten=%.2fdB expRms=%.4f shRms=%.4f low=%.2f mid=%.2f "
                     "high=%.2f expCent=%.0fHz shCent=%.0fHz)\n",
                     windAttenuationDecibels, exposedWindMetrics.rootMeanSquare, shelteredWindMetrics.rootMeanSquare,
                     exposedWindMetrics.lowBandEnergyRatio, exposedWindMetrics.midBandEnergyRatio,
                     exposedWindMetrics.highBandEnergyRatio, exposedWindMetrics.spectralCentroidHertz,
                     shelteredWindMetrics.spectralCentroidHertz);
        return false;
    }
    maybeExportReferenceClip(referenceExportDirectory, "01_wind_exposed_ridge.wav", exposedWindBuffer, sampleRateHertz);
    maybeExportReferenceClip(referenceExportDirectory, "02_wind_sheltered_lee.wav", shelteredWindBuffer,
                             sampleRateHertz);

    // 2. Minnaert (1933) / van den Doel (2005) single-bubble frequency law + stream vs heavy surf beds.
    const double expectedTwoMillimeterFrequencyHertz = computeMinnaertBubbleFrequencyHertz(0.002);
    const double expectedFourMillimeterFrequencyHertz = computeMinnaertBubbleFrequencyHertz(0.004);
    if (std::abs(expectedTwoMillimeterFrequencyHertz / expectedFourMillimeterFrequencyHertz - 2.0) > 1.0e-6 ||
        std::abs(expectedTwoMillimeterFrequencyHertz - 1'631.8) > 15.0) {
        std::fprintf(stderr, "[FAIL] ProceduralAudio Minnaert frequency formula (f2mm=%.1f f4mm=%.1f)\n",
                     expectedTwoMillimeterFrequencyHertz, expectedFourMillimeterFrequencyHertz);
        return false;
    }

    const std::size_t singleBubbleFrames = sampleRateHertz / 8U;
    std::vector<float> bubbleTwoMillimeterBuffer(singleBubbleFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> bubbleFourMillimeterBuffer(singleBubbleFrames * audioStereoChannelCount, 0.0f);
    {
        TurbulentFluidState smallBubbleState{};
        initializeTurbulentFluidState(smallBubbleState, 201U);
        spawnMinnaertBubbleVoice(smallBubbleState, 0.002, standardAtmosphericPressurePascals,
                                 referenceLiquidDensityKilogramsPerCubicMeter, 0.85, 0.0,
                                 static_cast<float>(sampleRateHertz));
        ProceduralAudioSceneParameters silentFlow{};
        for (std::size_t frameIndex = 0U; frameIndex < singleBubbleFrames; ++frameIndex) {
            const StereoAudioSample sample =
                synthesizeTurbulentFluidSample(smallBubbleState, silentFlow, static_cast<float>(sampleRateHertz));
            bubbleTwoMillimeterBuffer[frameIndex * 2U] = sample.left;
            bubbleTwoMillimeterBuffer[frameIndex * 2U + 1U] = sample.right;
        }

        TurbulentFluidState largeBubbleState{};
        initializeTurbulentFluidState(largeBubbleState, 202U);
        spawnMinnaertBubbleVoice(largeBubbleState, 0.004, standardAtmosphericPressurePascals,
                                 referenceLiquidDensityKilogramsPerCubicMeter, 0.85, 0.0,
                                 static_cast<float>(sampleRateHertz));
        for (std::size_t frameIndex = 0U; frameIndex < singleBubbleFrames; ++frameIndex) {
            const StereoAudioSample sample =
                synthesizeTurbulentFluidSample(largeBubbleState, silentFlow, static_cast<float>(sampleRateHertz));
            bubbleFourMillimeterBuffer[frameIndex * 2U] = sample.left;
            bubbleFourMillimeterBuffer[frameIndex * 2U + 1U] = sample.right;
        }
    }
    const SignalQualityMetrics smallBubbleMetrics =
        analyzeStereoSignalQuality(bubbleTwoMillimeterBuffer, sampleRateHertz, 0U, 2'048U);
    const SignalQualityMetrics largeBubbleMetrics =
        analyzeStereoSignalQuality(bubbleFourMillimeterBuffer, sampleRateHertz, 0U, 2'048U);
    if (!(smallBubbleMetrics.spectralCentroidHertz > largeBubbleMetrics.spectralCentroidHertz * 1.65) ||
        smallBubbleMetrics.peakFrequencyHertz < 1'400.0 || largeBubbleMetrics.peakFrequencyHertz > 1'100.0) {
        std::fprintf(stderr, "[FAIL] ProceduralAudio Minnaert bubble spectrum (2mmPeak=%.0fHz 4mmPeak=%.0fHz)\n",
                     smallBubbleMetrics.peakFrequencyHertz, largeBubbleMetrics.peakFrequencyHertz);
        return false;
    }

    const std::size_t fluidFrames = static_cast<std::size_t>(sampleRateHertz) * 2U;
    std::vector<float> streamBuffer(fluidFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> surfBuffer(fluidFrames * audioStereoChannelCount, 0.0f);
    {
        CompositeProceduralAudioState streamState{};
        initializeCompositeProceduralAudioState(streamState, sampleRateHertz, 203U);
        ProceduralAudioSceneParameters streamParameters{};
        streamParameters.fluidDischargeCubicMetersPerSecond = 1.6;
        streamParameters.fluidSurfaceSpeedMetersPerSecond = 1.4;
        streamParameters.fluidDepthMeters = 0.45;
        streamParameters.fluidBreakingFoamFraction = 0.14;
        streamParameters.fluidSourceDistanceMeters = 2.5;
        renderCompositeProceduralAudioBlock(streamState, streamParameters, streamBuffer, fluidFrames);

        CompositeProceduralAudioState surfState{};
        initializeCompositeProceduralAudioState(surfState, sampleRateHertz, 204U);
        ProceduralAudioSceneParameters surfParameters{};
        surfParameters.fluidDischargeCubicMetersPerSecond = 18.0;
        surfParameters.fluidSurfaceSpeedMetersPerSecond = 4.2;
        surfParameters.fluidDepthMeters = 2.2;
        surfParameters.fluidBreakingFoamFraction = 0.85;
        surfParameters.fluidWaveExposureFraction = 0.90;
        surfParameters.fluidSourceDistanceMeters = 3.5;
        renderCompositeProceduralAudioBlock(surfState, surfParameters, surfBuffer, fluidFrames);
    }
    const SignalQualityMetrics streamMetrics =
        analyzeStereoSignalQuality(streamBuffer, sampleRateHertz, sampleRateHertz / 2U, 4'096U);
    const SignalQualityMetrics surfMetrics =
        analyzeStereoSignalQuality(surfBuffer, sampleRateHertz, sampleRateHertz / 2U, 4'096U);
    if (!streamMetrics.allFinite || !surfMetrics.allFinite || streamMetrics.rootMeanSquare < 0.008 ||
        surfMetrics.rootMeanSquare <= streamMetrics.rootMeanSquare || streamMetrics.crestFactor < 3.0) {
        std::fprintf(stderr, "[FAIL] ProceduralAudio turbulent fluid gate (streamRms=%.4f crest=%.2f surfRms=%.4f)\n",
                     streamMetrics.rootMeanSquare, streamMetrics.crestFactor, surfMetrics.rootMeanSquare);
        return false;
    }
    maybeExportReferenceClip(referenceExportDirectory, "03_fluid_stream_bubbles.wav", streamBuffer, sampleRateHertz);
    maybeExportReferenceClip(referenceExportDirectory, "04_fluid_cascade_surf.wav", surfBuffer, sampleRateHertz);

    // 3. Pure Single-Event Solid Impacts, Voice-Burst Coalescing, Decoupled Ballistic Debris, and Footsteps.
    const std::size_t impactFrames = sampleRateHertz;
    std::vector<float> stiffStoneImpact(impactFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> porousRegolithImpact(impactFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> dopplerApproachingImpact(impactFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> dopplerRecedingImpact(impactFrames * audioStereoChannelCount, 0.0f);
    {
        ProceduralAudioSceneParameters quietScene{};
        CompositeProceduralAudioState stiffState{};
        initializeCompositeProceduralAudioState(stiffState, sampleRateHertz, 301U);
        triggerCompositeSolidImpactEvent(stiffState,
                                         SolidImpactEvent{
                                             .impactImpulseNewtonSeconds = 22.0,
                                             .objectMassKilograms = 8.0,
                                             .objectRadiusMeters = 0.22,
                                             .densityKilogramsPerCubicMeter = 2'950.0,
                                             .yieldStrengthPascals = 1.6e8,
                                             .porosityFraction = 0.03,
                                             .distanceMeters = 2.0,
                                             .eventSeed = 31U,
                                         },
                                         1.0);
        renderCompositeProceduralAudioBlock(stiffState, quietScene, stiffStoneImpact, impactFrames);

        CompositeProceduralAudioState porousState{};
        initializeCompositeProceduralAudioState(porousState, sampleRateHertz, 301U);
        triggerCompositeSolidImpactEvent(porousState,
                                         SolidImpactEvent{
                                             .impactImpulseNewtonSeconds = 22.0,
                                             .objectMassKilograms = 8.0,
                                             .objectRadiusMeters = 0.22,
                                             .densityKilogramsPerCubicMeter = 620.0,
                                             .yieldStrengthPascals = 5.0e4,
                                             .porosityFraction = 0.72,
                                             .distanceMeters = 2.0,
                                             .eventSeed = 31U,
                                         },
                                         1.0);
        renderCompositeProceduralAudioBlock(porousState, quietScene, porousRegolithImpact, impactFrames);

        CompositeProceduralAudioState approachingState{};
        initializeCompositeProceduralAudioState(approachingState, sampleRateHertz, 302U);
        triggerCompositeSolidImpactEvent(approachingState,
                                         SolidImpactEvent{
                                             .impactImpulseNewtonSeconds = 28.0,
                                             .objectMassKilograms = 15.0,
                                             .objectRadiusMeters = 0.35,
                                             .densityKilogramsPerCubicMeter = 2'900.0,
                                             .yieldStrengthPascals = 1.4e8,
                                             .porosityFraction = 0.04,
                                             .distanceMeters = 3.0,
                                             .dopplerPitchRatio = 1.30,
                                             .eventSeed = 32U,
                                         },
                                         1.0);
        renderCompositeProceduralAudioBlock(approachingState, quietScene, dopplerApproachingImpact, impactFrames);

        CompositeProceduralAudioState recedingState{};
        initializeCompositeProceduralAudioState(recedingState, sampleRateHertz, 302U);
        triggerCompositeSolidImpactEvent(recedingState,
                                         SolidImpactEvent{
                                             .impactImpulseNewtonSeconds = 28.0,
                                             .objectMassKilograms = 15.0,
                                             .objectRadiusMeters = 0.35,
                                             .densityKilogramsPerCubicMeter = 2'900.0,
                                             .yieldStrengthPascals = 1.4e8,
                                             .porosityFraction = 0.04,
                                             .distanceMeters = 3.0,
                                             .dopplerPitchRatio = 0.76,
                                             .eventSeed = 32U,
                                         },
                                         1.0);
        renderCompositeProceduralAudioBlock(recedingState, quietScene, dopplerRecedingImpact, impactFrames);
    }
    const SignalQualityMetrics stiffMetrics =
        analyzeStereoSignalQuality(stiffStoneImpact, sampleRateHertz, 0U, 4'096U, true);
    const SignalQualityMetrics porousMetrics =
        analyzeStereoSignalQuality(porousRegolithImpact, sampleRateHertz, 0U, 4'096U, true);
    const SignalQualityMetrics dopplerHighMetrics =
        analyzeStereoSignalQuality(dopplerApproachingImpact, sampleRateHertz, 0U, 4'096U, true);
    const SignalQualityMetrics dopplerLowMetrics =
        analyzeStereoSignalQuality(dopplerRecedingImpact, sampleRateHertz, 0U, 4'096U, true);
    if (!(stiffMetrics.spectralCentroidHertz > porousMetrics.spectralCentroidHertz * 1.15) ||
        !(dopplerHighMetrics.spectralCentroidHertz > dopplerLowMetrics.spectralCentroidHertz * 1.18) ||
        stiffMetrics.maximumSingleBinEnergyRatio > 0.14 || stiffMetrics.highBandEnergyRatio < 0.025 ||
        stiffMetrics.spectralFlatness < 0.04) {
        std::fprintf(stderr,
                     "[FAIL] ProceduralAudio solid impact broadband/centroid gate (stiff=%.0fHz porous=%.0fHz "
                     "dopplerHi=%.0fHz dopplerLo=%.0fHz maxBin=%.3f high=%.2f flat=%.3f)\n",
                     stiffMetrics.spectralCentroidHertz, porousMetrics.spectralCentroidHertz,
                     dopplerHighMetrics.spectralCentroidHertz, dopplerLowMetrics.spectralCentroidHertz,
                     stiffMetrics.maximumSingleBinEnergyRatio, stiffMetrics.highBandEnergyRatio,
                     stiffMetrics.spectralFlatness);
        return false;
    }

    // Mass-scaled rigid-body stone drops on an open hard stone plain (1.2 m drop, v ~= 4.85 m/s, g = 9.81 m/s^2):
    // compare a 0.10 kg pebble (crisp high-frequency crack + lively multi-skip wobble) against a 2.4 kg heavy stone
    // (heavy deep seismic bedrock thud + max 1..2 heavy bounces "boooom -> boom -> bom") under the same physical law.
    const std::size_t openStoneThrowFrames = (static_cast<std::size_t>(sampleRateHertz) * 14U) / 10U;
    std::vector<float> openStoneThrowBuffer(openStoneThrowFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> openPebbleDropBuffer(openStoneThrowFrames * audioStereoChannelCount, 0.0f);
    {
        const SolidImpactEvent heavyRock{
            .impactImpulseNewtonSeconds = 11.6,
            .objectMassKilograms = 2.4,
            .objectRadiusMeters = 0.058,
            .densityKilogramsPerCubicMeter = 2'900.0,
            .yieldStrengthPascals = 1.8e8,
            .porosityFraction = 0.02,
            .distanceMeters = 2.5,
            .stereoPan = -0.10,
            .dopplerPitchRatio = 1.0,
            .eventSeed = 360U,
        };
        const SolidImpactEvent smallPebble{
            .impactImpulseNewtonSeconds = 0.485,
            .objectMassKilograms = 0.10,
            .objectRadiusMeters = 0.020,
            .densityKilogramsPerCubicMeter = 2'900.0,
            .yieldStrengthPascals = 1.8e8,
            .porosityFraction = 0.02,
            .distanceMeters = 0.9,
            .stereoPan = -0.10,
            .dopplerPitchRatio = 1.0,
            .eventSeed = 361U,
        };
        std::array<ScheduledSolidImpactEvent, 12U> rockEarthSchedule{};
        std::array<ScheduledSolidImpactEvent, 12U> rockMoonSchedule{};
        std::array<ScheduledSolidImpactEvent, 12U> pebbleEarthSchedule{};
        std::array<ScheduledSolidImpactEvent, 12U> softMudBounceSchedule{};
        SolidImpactEvent softMudStone = heavyRock;
        softMudStone.porosityFraction = 0.80;
        softMudStone.yieldStrengthPascals = 3.0e4;
        const std::size_t rockEarthCount = generateRigidBodyBounceAndSettleSchedule(heavyRock, 9.81, rockEarthSchedule);
        const std::size_t rockMoonCount = generateRigidBodyBounceAndSettleSchedule(heavyRock, 1.62, rockMoonSchedule);
        const std::size_t pebbleEarthCount =
            generateRigidBodyBounceAndSettleSchedule(smallPebble, 9.81, pebbleEarthSchedule);
        const std::size_t softMudBounceCount =
            generateRigidBodyBounceAndSettleSchedule(softMudStone, 9.81, softMudBounceSchedule);
        if (rockEarthCount != 2U || rockMoonCount != 2U || pebbleEarthCount < 4U || softMudBounceCount != 0U ||
            rockEarthSchedule[0U].arrivalTimeOffsetSeconds < 0.24 ||
            !(rockMoonSchedule[0U].arrivalTimeOffsetSeconds > rockEarthSchedule[0U].arrivalTimeOffsetSeconds * 5.0)) {
            std::fprintf(stderr,
                         "[FAIL] ProceduralAudio mass-scaled bounce schedule gate (rock=%zu moon=%zu pebble=%zu "
                         "mud=%zu t0=%.3fs)\n",
                         rockEarthCount, rockMoonCount, pebbleEarthCount, softMudBounceCount,
                         rockEarthSchedule[0U].arrivalTimeOffsetSeconds);
            return false;
        }

        renderScheduledImpactSequence(
            heavyRock, std::span<const ScheduledSolidImpactEvent>{rockEarthSchedule}.first(rockEarthCount),
            openStoneThrowBuffer, sampleRateHertz, 360U);
        renderScheduledImpactSequence(
            smallPebble, std::span<const ScheduledSolidImpactEvent>{pebbleEarthSchedule}.first(pebbleEarthCount),
            openPebbleDropBuffer, sampleRateHertz, 361U);

        const SignalQualityMetrics heavyRockMetrics =
            analyzeStereoSignalQuality(openStoneThrowBuffer, sampleRateHertz, 0U, 4'096U, true);
        const SignalQualityMetrics smallPebbleMetrics =
            analyzeStereoSignalQuality(openPebbleDropBuffer, sampleRateHertz, 0U, 2'048U, true);
        const double postSettleSilenceRootMeanSquare =
            computeRootMeanSquareSlice(openStoneThrowBuffer, (sampleRateHertz * 105U) / 100U, openStoneThrowFrames);
        if (!(heavyRockMetrics.lowBandEnergyRatio > smallPebbleMetrics.lowBandEnergyRatio * 4.0) ||
            !(smallPebbleMetrics.spectralCentroidHertz > heavyRockMetrics.spectralCentroidHertz * 1.4) ||
            heavyRockMetrics.lowBandEnergyRatio < 0.26 || postSettleSilenceRootMeanSquare > 1.0e-4) {
            std::fprintf(stderr,
                         "[FAIL] ProceduralAudio mass scaling gate (rockLow=%.2f pebbleLow=%.2f rockCent=%.0fHz "
                         "pebbleCent=%.0fHz tail=%.6f)\n",
                         heavyRockMetrics.lowBandEnergyRatio, smallPebbleMetrics.lowBandEnergyRatio,
                         heavyRockMetrics.spectralCentroidHertz, smallPebbleMetrics.spectralCentroidHertz,
                         postSettleSilenceRootMeanSquare);
            return false;
        }
    }

    // Verify decoupled approximate ballistic sub-debris schedule scales inversely with planetary gravity (Moon vs
    // Earth) and preserves a clean mid-air flight gap before fragments land, AND verify 50-impact burst voice
    // coalescing.
    {
        const SolidImpactEvent primaryBoulder{
            .impactImpulseNewtonSeconds = 45.0,
            .objectMassKilograms = 30.0,
            .objectRadiusMeters = 0.40,
            .densityKilogramsPerCubicMeter = 2'900.0,
            .yieldStrengthPascals = 1.6e8,
            .porosityFraction = 0.03,
            .distanceMeters = 2.5,
            .eventSeed = 340U,
        };
        std::array<ScheduledSolidImpactEvent, 24U> earthSchedule{};
        std::array<ScheduledSolidImpactEvent, 24U> moonSchedule{};
        const std::size_t earthCount = generateBallisticSubDebrisImpactSchedule(primaryBoulder, 9.81, earthSchedule);
        const std::size_t moonCount = generateBallisticSubDebrisImpactSchedule(primaryBoulder, 1.62, moonSchedule);
        if (earthCount < 4U || moonCount != earthCount || earthSchedule[0U].arrivalTimeOffsetSeconds < 0.24 ||
            std::abs((moonSchedule[0U].arrivalTimeOffsetSeconds / earthSchedule[0U].arrivalTimeOffsetSeconds) -
                     (9.81 / 1.62)) > 1.0e-3) {
            std::fprintf(
                stderr,
                "[FAIL] ProceduralAudio ballistic gravity schedule gate (count=%zu earthT0=%.3fs moonT0=%.3fs)\n",
                earthCount, earthSchedule[0U].arrivalTimeOffsetSeconds, moonSchedule[0U].arrivalTimeOffsetSeconds);
            return false;
        }

        // Render decoupled Earth boulder + ballistic fragment schedule as explicit separate SolidImpactEvents.
        const std::size_t ballisticFrames = static_cast<std::size_t>(sampleRateHertz) * 2U;
        std::vector<float> ballisticBuffer(ballisticFrames * audioStereoChannelCount, 0.0f);
        CompositeProceduralAudioState ballisticState{};
        initializeCompositeProceduralAudioState(ballisticState, sampleRateHertz, 340U);
        ProceduralAudioSceneParameters quietScene{};
        triggerCompositeSolidImpactEvent(ballisticState, primaryBoulder, 1.0);
        std::size_t cursorFrame = 0U;
        for (std::size_t eventIndex = 0U; eventIndex < earthCount; ++eventIndex) {
            const auto targetFrame =
                std::min<std::size_t>(static_cast<std::size_t>(earthSchedule[eventIndex].arrivalTimeOffsetSeconds *
                                                               static_cast<double>(sampleRateHertz)),
                                      ballisticFrames);
            if (targetFrame > cursorFrame) {
                renderCompositeProceduralAudioBlock(
                    ballisticState, quietScene,
                    std::span<float>{ballisticBuffer}.subspan(cursorFrame * 2U, (targetFrame - cursorFrame) * 2U),
                    targetFrame - cursorFrame);
                cursorFrame = targetFrame;
            }
            triggerCompositeSolidImpactEvent(ballisticState, earthSchedule[eventIndex].impactEvent, 1.0);
        }
        if (cursorFrame < ballisticFrames) {
            renderCompositeProceduralAudioBlock(
                ballisticState, quietScene,
                std::span<float>{ballisticBuffer}.subspan(cursorFrame * 2U, (ballisticFrames - cursorFrame) * 2U),
                ballisticFrames - cursorFrame);
        }
        const double slamRootMeanSquare = computeRootMeanSquareSlice(ballisticBuffer, 0U, sampleRateHertz / 12U);
        const double gapRootMeanSquare =
            computeRootMeanSquareSlice(ballisticBuffer, (sampleRateHertz * 14U) / 100U, (sampleRateHertz * 24U) / 100U);
        const double landingsRootMeanSquare = computeRootMeanSquareSlice(
            ballisticBuffer, (sampleRateHertz * 28U) / 100U, (sampleRateHertz * 120U) / 100U);
        if (!(slamRootMeanSquare > gapRootMeanSquare * 4.0) || !(landingsRootMeanSquare > gapRootMeanSquare * 1.5)) {
            std::fprintf(stderr, "[FAIL] ProceduralAudio ballistic flight gap gate (slam=%.5f gap=%.5f land=%.5f)\n",
                         slamRootMeanSquare, gapRootMeanSquare, landingsRootMeanSquare);
            return false;
        }
        maybeExportReferenceClip(referenceExportDirectory, "09_impact_ballistic_debris_earth.wav", ballisticBuffer,
                                 sampleRateHertz);

        // Burst voice-coalescing test: 50 simultaneous rockslide impacts coalesce within 12 voices without clipping.
        CompositeProceduralAudioState burstState{};
        initializeCompositeProceduralAudioState(burstState, sampleRateHertz, 341U);
        for (std::uint64_t burstIndex = 0U; burstIndex < 50U; ++burstIndex) {
            SolidImpactEvent clast = primaryBoulder;
            clast.impactImpulseNewtonSeconds = 8.0;
            clast.objectMassKilograms = 1.5;
            clast.objectRadiusMeters = 0.08;
            clast.stereoPan = -0.4 + 0.8 * (static_cast<double>(burstIndex % 5U) / 4.0);
            clast.eventSeed = 1'000U + burstIndex;
            triggerCompositeSolidImpactEvent(burstState, clast, 1.0);
        }
        std::vector<float> burstBuffer(4'096U * audioStereoChannelCount, 0.0f);
        renderCompositeProceduralAudioBlock(burstState, quietScene, burstBuffer, 4'096U);
        const SignalQualityMetrics burstMetrics = analyzeStereoSignalQuality(burstBuffer, sampleRateHertz, 0U, 4'096U);
        if (burstState.modalImpactsAndSteps.coalescedImpactCount < 35U || !burstMetrics.allFinite ||
            burstMetrics.peakAmplitude > 0.99) {
            std::fprintf(stderr, "[FAIL] ProceduralAudio burst coalescing gate (coalesced=%llu peak=%.3f)\n",
                         static_cast<unsigned long long>(burstState.modalImpactsAndSteps.coalescedImpactCount),
                         burstMetrics.peakAmplitude);
            return false;
        }

        // Regression checks for P1/P2 review findings:
        // (a) Toe-roll footstep with porosity=0.011770345 at 48 kHz where float sin(pi_v) rounds negative must stay
        //     strictly finite and never latch master audio to NaN/silence.
        // (b) Small dry chip preceding a heavy wet boulder by 5 ms at identical pan must not swallow the boulder tail.
        // (c) Non-finite event fields (NaN stereoPan/porosity) must never cause UB or NaN output.
        CompositeProceduralAudioState edgeState{};
        initializeCompositeProceduralAudioState(edgeState, sampleRateHertz, 342U);
        triggerCompositeSolidImpactEvent(edgeState,
                                         SolidImpactEvent{
                                             .impactImpulseNewtonSeconds = 10.0,
                                             .objectMassKilograms = 2.5,
                                             .objectRadiusMeters = 0.11,
                                             .densityKilogramsPerCubicMeter = 2'900.0,
                                             .yieldStrengthPascals = 1.6e8,
                                             .porosityFraction = 0.011770345,
                                             .distanceMeters = 1.65,
                                             .isFootstepContact = true,
                                             .eventSeed = 342U,
                                         },
                                         1.0);
        std::vector<float> edgeBuffer((sampleRateHertz / 4U) * audioStereoChannelCount, 0.0f);
        renderCompositeProceduralAudioBlock(edgeState, quietScene, edgeBuffer, sampleRateHertz / 4U);
        SolidImpactEvent nonFiniteEvent = primaryBoulder;
        nonFiniteEvent.stereoPan = std::numeric_limits<double>::quiet_NaN();
        nonFiniteEvent.porosityFraction = std::numeric_limits<double>::quiet_NaN();
        std::array<ScheduledSolidImpactEvent, 12U> nonFiniteSchedule{};
        const std::size_t nonFiniteScheduleCount =
            generateBallisticSubDebrisImpactSchedule(nonFiniteEvent, 9.81, nonFiniteSchedule);
        triggerCompositeSolidImpactEvent(edgeState, nonFiniteEvent, 1.0);
        renderCompositeProceduralAudioBlock(edgeState, quietScene, edgeBuffer, sampleRateHertz / 4U);
        const SignalQualityMetrics postEdgeMetrics =
            analyzeStereoSignalQuality(edgeBuffer, sampleRateHertz, 0U, 4'096U);
        if (!postEdgeMetrics.allFinite || postEdgeMetrics.rootMeanSquare < 1.0e-4 || nonFiniteScheduleCount == 0U ||
            !std::isfinite(nonFiniteSchedule[0U].arrivalTimeOffsetSeconds)) {
            std::fprintf(
                stderr, "[FAIL] ProceduralAudio non-finite/sin(pi_v) finiteness regression gate (finite=%d rms=%.5f)\n",
                postEdgeMetrics.allFinite ? 1 : 0, postEdgeMetrics.rootMeanSquare);
            return false;
        }

        CompositeProceduralAudioState scaleGuardState{};
        initializeCompositeProceduralAudioState(scaleGuardState, sampleRateHertz, 343U);
        SolidImpactEvent dryChip = primaryBoulder;
        dryChip.impactImpulseNewtonSeconds = 1.2;
        dryChip.objectMassKilograms = 0.12;
        dryChip.objectRadiusMeters = 0.04;
        dryChip.eventSeed = 343U;
        SolidImpactEvent wetBoulder = primaryBoulder;
        wetBoulder.moistureFraction = 0.95;
        wetBoulder.shallowFluidDepthMeters = 0.18;
        wetBoulder.eventSeed = 344U;
        triggerCompositeSolidImpactEvent(scaleGuardState, dryChip, 1.0);
        const std::size_t fiveMillisecondsFrames = sampleRateHertz / 200U;
        std::vector<float> scaleGuardBuffer((sampleRateHertz / 2U) * audioStereoChannelCount, 0.0f);
        renderCompositeProceduralAudioBlock(scaleGuardState, quietScene,
                                            std::span<float>{scaleGuardBuffer}.subspan(0U, fiveMillisecondsFrames * 2U),
                                            fiveMillisecondsFrames);
        triggerCompositeSolidImpactEvent(scaleGuardState, wetBoulder, 1.0);
        renderCompositeProceduralAudioBlock(
            scaleGuardState, quietScene,
            std::span<float>{scaleGuardBuffer}.subspan(fiveMillisecondsFrames * 2U,
                                                       (sampleRateHertz / 2U - fiveMillisecondsFrames) * 2U),
            sampleRateHertz / 2U - fiveMillisecondsFrames);
        const double wetBoulderTailRootMeanSquare = computeRootMeanSquareSlice(
            scaleGuardBuffer, (sampleRateHertz * 12U) / 100U, (sampleRateHertz * 22U) / 100U);
        if (scaleGuardState.modalImpactsAndSteps.coalescedImpactCount != 0U || wetBoulderTailRootMeanSquare < 0.005) {
            std::fprintf(
                stderr, "[FAIL] ProceduralAudio small-chip/heavy-boulder coalescing guard (coalesced=%llu tail=%.5f)\n",
                static_cast<unsigned long long>(scaleGuardState.modalImpactsAndSteps.coalescedImpactCount),
                wetBoulderTailRootMeanSquare);
            return false;
        }
    }

    // Export combined footsteps showcase (6 s: 2 s hard bedrock -> 2 s loose porous regolith -> 2 s shallow wading).
    const std::size_t footstepsFrames = static_cast<std::size_t>(sampleRateHertz) * 6U;
    std::vector<float> footstepsBuffer(footstepsFrames * audioStereoChannelCount, 0.0f);
    {
        CompositeProceduralAudioState stepsState{};
        initializeCompositeProceduralAudioState(stepsState, sampleRateHertz, 305U);
        const std::size_t segmentFrames = footstepsFrames / 3U;
        ProceduralAudioSceneParameters stepParameters{};
        stepParameters.listenerGrounded = true;
        stepParameters.groundedStrideSpeedMetersPerSecond = 4.6;
        // Segment 1: dense hard bedrock
        stepParameters.substrateDensityKilogramsPerCubicMeter = 2'900.0;
        stepParameters.substrateYieldStrengthPascals = 1.6e8;
        stepParameters.substratePorosityFraction = 0.04;
        renderCompositeProceduralAudioBlock(stepsState, stepParameters,
                                            std::span<float>{footstepsBuffer}.subspan(0U, segmentFrames * 2U),
                                            segmentFrames);
        // Segment 2: porous loose regolith/gravel/snow
        stepParameters.substrateDensityKilogramsPerCubicMeter = 650.0;
        stepParameters.substrateYieldStrengthPascals = 6.0e4;
        stepParameters.substratePorosityFraction = 0.70;
        renderCompositeProceduralAudioBlock(
            stepsState, stepParameters,
            std::span<float>{footstepsBuffer}.subspan(segmentFrames * 2U, segmentFrames * 2U), segmentFrames);
        // Segment 3: shallow liquid wading
        stepParameters.substrateDensityKilogramsPerCubicMeter = 2'100.0;
        stepParameters.substrateYieldStrengthPascals = 4.0e6;
        stepParameters.substratePorosityFraction = 0.28;
        stepParameters.substrateMoistureFraction = 0.95;
        stepParameters.substrateShallowFluidDepthMeters = 0.14;
        const std::size_t remainingFrames = footstepsFrames - segmentFrames * 2U;
        renderCompositeProceduralAudioBlock(
            stepsState, stepParameters,
            std::span<float>{footstepsBuffer}.subspan(segmentFrames * 4U, remainingFrames * 2U), remainingFrames);
    }
    const SignalQualityMetrics footstepsMetrics =
        analyzeStereoSignalQuality(footstepsBuffer, sampleRateHertz, sampleRateHertz / 8U, 8'192U);
    if (!footstepsMetrics.allFinite || footstepsMetrics.rootMeanSquare < 0.008 ||
        footstepsMetrics.maximumSingleBinEnergyRatio > 0.14 || footstepsMetrics.lowBandEnergyRatio < 0.18 ||
        footstepsMetrics.spectralFlatness < 0.05) {
        std::fprintf(
            stderr,
            "[FAIL] ProceduralAudio footsteps broadband weight gate (rms=%.5f maxBin=%.3f low=%.2f flat=%.3f)\n",
            footstepsMetrics.rootMeanSquare, footstepsMetrics.maximumSingleBinEnergyRatio,
            footstepsMetrics.lowBandEnergyRatio, footstepsMetrics.spectralFlatness);
        return false;
    }
    maybeExportReferenceClip(referenceExportDirectory, "05_footsteps_dense_porous_wet.wav", footstepsBuffer,
                             sampleRateHertz);
    maybeExportReferenceClip(referenceExportDirectory, "06_impact_modal_doppler.wav", openStoneThrowBuffer,
                             sampleRateHertz);
    maybeExportReferenceClip(referenceExportDirectory, "06a_pebble_100g_open_stone.wav", openPebbleDropBuffer,
                             sampleRateHertz);

    // 4. Atmospheric Shock Wave / Thunder (close 80 m crack vs distant 1400 m low-frequency rolling thunder)
    //    AND end-to-end #809 Auto-RT60 reverb comparison (open terrain vs realistic semi-enclosed rock cavern).
    const std::size_t thunderFrames = static_cast<std::size_t>(sampleRateHertz) * 3U;
    const std::size_t cavernFrames = (static_cast<std::size_t>(sampleRateHertz) * 7U) / 2U;
    std::vector<float> closeThunderBuffer(thunderFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> distantThunderBuffer(thunderFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> enclosedReverbBuffer(cavernFrames * audioStereoChannelCount, 0.0f);
    {
        const AcousticRayTracingConfiguration acousticConfiguration{
            .rayCount = 24U,
            .maximumRayDistanceMeters = 72.0,
            .meanSurfacePorosityFraction = 0.14,
            .meanSurfaceRoughnessFraction = 0.78,
        };
        SignedDistanceFieldQuery openQuery{};
        openQuery.customSignedDistanceEvaluator = &evaluateFlatGroundDistance;
        const AcousticEnvironmentSnapshot openAcoustics = evaluateAcousticRayTracing(
            openQuery, {0.0, 1.65, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, -1.0}, acousticConfiguration);

        SignedDistanceFieldQuery cavityQuery{};
        cavityQuery.customSignedDistanceEvaluator = &evaluateSemiEnclosedStoneCavernDistance;
        const AcousticEnvironmentSnapshot cavityAcoustics = evaluateAcousticRayTracing(
            cavityQuery, {0.0, 2.0, -1.5}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, -1.0}, acousticConfiguration);

        ProceduralAudioSceneParameters openScene{};
        openScene.acousticEnvironment = openAcoustics;
        ProceduralAudioSceneParameters cavityScene{};
        cavityScene.acousticEnvironment = cavityAcoustics;

        CompositeProceduralAudioState closeState{};
        initializeCompositeProceduralAudioState(closeState, sampleRateHertz, 401U);
        triggerCompositeAtmosphericShockWaveEvent(closeState, AtmosphericShockWaveEvent{
                                                                  .blastEnergyJoules = 3.5e7,
                                                                  .propagationDistanceMeters = 80.0,
                                                                  .channelLengthMeters = 320.0,
                                                                  .includeSupersonicCrack = true,
                                                                  .eventSeed = 401U,
                                                              });
        renderCompositeProceduralAudioBlock(closeState, openScene, closeThunderBuffer, thunderFrames);

        CompositeProceduralAudioState distantState{};
        initializeCompositeProceduralAudioState(distantState, sampleRateHertz, 402U);
        triggerCompositeAtmosphericShockWaveEvent(distantState, AtmosphericShockWaveEvent{
                                                                    .blastEnergyJoules = 8.0e7,
                                                                    .propagationDistanceMeters = 1'400.0,
                                                                    .channelLengthMeters = 900.0,
                                                                    .includeSupersonicCrack = true,
                                                                    .eventSeed = 402U,
                                                                });
        renderCompositeProceduralAudioBlock(distantState, openScene, distantThunderBuffer, thunderFrames);

        // Compare identical boulder slam in open plain vs semi-enclosed rock cavern through Auto-RT60 Hadamard FDN.
        std::vector<float> openImpulseBuffer(cavernFrames * audioStereoChannelCount, 0.0f);
        CompositeProceduralAudioState openImpulseState{};
        initializeCompositeProceduralAudioState(openImpulseState, sampleRateHertz, 403U);
        CompositeProceduralAudioState cavityImpulseState{};
        initializeCompositeProceduralAudioState(cavityImpulseState, sampleRateHertz, 403U);
        const SolidImpactEvent testBlastImpulse{
            .impactImpulseNewtonSeconds = 45.0,
            .objectMassKilograms = 30.0,
            .objectRadiusMeters = 0.40,
            .densityKilogramsPerCubicMeter = 2'900.0,
            .yieldStrengthPascals = 1.6e8,
            .porosityFraction = 0.03,
            .distanceMeters = 2.0,
            .eventSeed = 403U,
        };
        triggerCompositeSolidImpactEvent(openImpulseState, testBlastImpulse, 1.0);
        triggerCompositeSolidImpactEvent(cavityImpulseState, testBlastImpulse, 1.0);
        renderCompositeProceduralAudioBlock(openImpulseState, openScene, openImpulseBuffer, cavernFrames);
        renderCompositeProceduralAudioBlock(cavityImpulseState, cavityScene, enclosedReverbBuffer, cavernFrames);

        const double openTailRootMeanSquare =
            computeRootMeanSquareSlice(openImpulseBuffer, sampleRateHertz / 2U, sampleRateHertz);
        const double cavityTailRootMeanSquare =
            computeRootMeanSquareSlice(enclosedReverbBuffer, sampleRateHertz / 2U, sampleRateHertz);
        const double reverbTailGainDecibels =
            20.0 * std::log10(std::max(cavityTailRootMeanSquare, 1.0e-7) / std::max(openTailRootMeanSquare, 1.0e-7));
        if (reverbTailGainDecibels < 15.0) {
            std::fprintf(stderr,
                         "[FAIL] ProceduralAudio Auto-RT60 cavity tail delta too small (%.2fdB open=%.5f cav=%.5f)\n",
                         reverbTailGainDecibels, openTailRootMeanSquare, cavityTailRootMeanSquare);
            return false;
        }
    }

    const SignalQualityMetrics closeThunderMetrics =
        analyzeStereoSignalQuality(closeThunderBuffer, sampleRateHertz, 0U, 4'096U);
    const SignalQualityMetrics distantThunderMetrics =
        analyzeStereoSignalQuality(distantThunderBuffer, sampleRateHertz, 0U, 8'192U);
    if (!closeThunderMetrics.allFinite || !distantThunderMetrics.allFinite ||
        distantThunderMetrics.lowBandEnergyRatio < 0.60 ||
        !(closeThunderMetrics.spectralCentroidHertz > distantThunderMetrics.spectralCentroidHertz * 1.15)) {
        std::fprintf(stderr,
                     "[FAIL] ProceduralAudio thunder spectrum gate (closeCentroid=%.0fHz distCentroid=%.0fHz "
                     "distLow=%.2f)\n",
                     closeThunderMetrics.spectralCentroidHertz, distantThunderMetrics.spectralCentroidHertz,
                     distantThunderMetrics.lowBandEnergyRatio);
        return false;
    }
    maybeExportReferenceClip(referenceExportDirectory, "07_thunder_distant_rolling.wav", distantThunderBuffer,
                             sampleRateHertz);
    maybeExportReferenceClip(referenceExportDirectory, "08_impact_enclosed_cavity_reverb.wav", enclosedReverbBuffer,
                             sampleRateHertz);

    // 5. Vacuum silence law + bitwise replay determinism + RIFF/WAVE writer round-trip verification.
    const std::size_t determinismFrames = 4'096U;
    std::vector<float> vacuumBuffer(determinismFrames * audioStereoChannelCount, 1.0f);
    std::vector<float> replayA(determinismFrames * audioStereoChannelCount, 0.0f);
    std::vector<float> replayB(determinismFrames * audioStereoChannelCount, 0.0f);
    {
        CompositeProceduralAudioState vacuumState{};
        initializeCompositeProceduralAudioState(vacuumState, sampleRateHertz, 501U);
        ProceduralAudioSceneParameters vacuumParameters{};
        vacuumParameters.atmosphericPressureScale = 0.0;
        vacuumParameters.shelteredWindSpeedMetersPerSecond = 20.0;
        vacuumParameters.fluidDischargeCubicMetersPerSecond = 10.0;
        renderCompositeProceduralAudioBlock(vacuumState, vacuumParameters, vacuumBuffer, determinismFrames);

        CompositeProceduralAudioState stateA{};
        CompositeProceduralAudioState stateB{};
        initializeCompositeProceduralAudioState(stateA, sampleRateHertz, 502U);
        initializeCompositeProceduralAudioState(stateB, sampleRateHertz, 502U);
        ProceduralAudioSceneParameters replayParameters{};
        replayParameters.shelteredWindSpeedMetersPerSecond = 11.0;
        replayParameters.fluidDischargeCubicMetersPerSecond = 2.0;
        replayParameters.listenerGrounded = true;
        replayParameters.groundedStrideSpeedMetersPerSecond = 4.6;
        renderCompositeProceduralAudioBlock(stateA, replayParameters, replayA, determinismFrames);
        renderCompositeProceduralAudioBlock(stateB, replayParameters, replayB, determinismFrames);
    }
    if (computeRootMeanSquareSlice(vacuumBuffer, 0U, determinismFrames) > 1.0e-6 || replayA != replayB) {
        std::fprintf(stderr, "[FAIL] ProceduralAudio vacuum silence or bitwise determinism check failed\n");
        return false;
    }

    // Verify in-place zero-allocation silence clears ringing impacts, shock waves, and cavern reverb tails cleanly.
    {
        const AcousticRayTracingConfiguration silenceCavityConfiguration{
            .rayCount = 24U,
            .maximumRayDistanceMeters = 72.0,
            .meanSurfacePorosityFraction = 0.14,
            .meanSurfaceRoughnessFraction = 0.78,
        };
        SignedDistanceFieldQuery silenceCavityQuery{};
        silenceCavityQuery.customSignedDistanceEvaluator = &evaluateSemiEnclosedStoneCavernDistance;
        const AcousticEnvironmentSnapshot silenceCavityEnvironment =
            evaluateAcousticRayTracing(silenceCavityQuery, {0.0, 2.0, -1.5}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0},
                                       {0.0, 0.0, -1.0}, silenceCavityConfiguration);

        CompositeProceduralAudioState ringingState{};
        initializeCompositeProceduralAudioState(ringingState, sampleRateHertz, 503U);
        ProceduralAudioSceneParameters ringingParameters{};
        ringingParameters.acousticEnvironment = silenceCavityEnvironment;
        ringingParameters.shelteredWindSpeedMetersPerSecond = 14.0;
        ringingParameters.fluidDischargeCubicMetersPerSecond = 3.0;
        triggerCompositeSolidImpactEvent(ringingState,
                                         SolidImpactEvent{
                                             .impactImpulseNewtonSeconds = 20.0,
                                             .objectMassKilograms = 4.0,
                                             .objectRadiusMeters = 0.14,
                                             .densityKilogramsPerCubicMeter = 2'850.0,
                                             .yieldStrengthPascals = 1.4e8,
                                             .porosityFraction = 0.04,
                                             .distanceMeters = 2.0,
                                             .eventSeed = 51U,
                                         },
                                         1.0);
        triggerCompositeAtmosphericShockWaveEvent(ringingState, AtmosphericShockWaveEvent{
                                                                    .blastEnergyJoules = 2.0e8,
                                                                    .propagationDistanceMeters = 180.0,
                                                                    .channelLengthMeters = 520.0,
                                                                    .atmosphericPressureScale = 1.0,
                                                                    .speedOfSoundMetersPerSecond = 340.0,
                                                                    .stereoPan = 0.0,
                                                                    .includeSupersonicCrack = true,
                                                                    .eventSeed = 52U,
                                                                });
        std::vector<float> activeBlock(determinismFrames * audioStereoChannelCount, 0.0f);
        renderCompositeProceduralAudioBlock(ringingState, ringingParameters, activeBlock, determinismFrames);
        const double activeRootMeanSquare = computeRootMeanSquareSlice(activeBlock, 0U, determinismFrames);
        silenceCompositeProceduralAudioState(ringingState);
        ProceduralAudioSceneParameters quietParameters{};
        quietParameters.acousticEnvironment = silenceCavityEnvironment;
        std::vector<float> silencedBlock(determinismFrames * audioStereoChannelCount, 1.0f);
        renderCompositeProceduralAudioBlock(ringingState, quietParameters, silencedBlock, determinismFrames);
        const double silencedRootMeanSquare = computeRootMeanSquareSlice(silencedBlock, 0U, determinismFrames);
        if (!(activeRootMeanSquare > 0.01) || silencedRootMeanSquare > 1.0e-7) {
            std::fprintf(stderr,
                         "[FAIL] ProceduralAudio in-place silence check failed (activeRms=%.5f silencedRms=%.8f)\n",
                         activeRootMeanSquare, silencedRootMeanSquare);
            return false;
        }
    }

    const std::filesystem::path temporaryWavePath =
        std::filesystem::temp_directory_path() / "derivean_procedural_audio_verify.wav";
    const auto writeOutcome = writeStereoWaveformAudioFile(temporaryWavePath, replayA, sampleRateHertz);
    if (!writeOutcome) {
        std::fprintf(stderr, "[FAIL] ProceduralAudio WAV write failed: %s\n", writeOutcome.error().c_str());
        return false;
    }
    const std::uintmax_t expectedWaveBytes = 44U + replayA.size() * sizeof(std::int16_t);
    const std::uintmax_t actualWaveBytes = std::filesystem::file_size(temporaryWavePath);
    std::ifstream headerVerifyStream(temporaryWavePath, std::ios::binary);
    char headerBytes[12]{};
    headerVerifyStream.read(headerBytes, 12);
    headerVerifyStream.close();
    std::error_code removeError;
    std::filesystem::remove(temporaryWavePath, removeError);
    if (actualWaveBytes != expectedWaveBytes || std::string(headerBytes, 4) != "RIFF" ||
        std::string(headerBytes + 8, 4) != "WAVE") {
        std::fprintf(stderr, "[FAIL] ProceduralAudio WAV header/size mismatch (actual=%llu expected=%llu)\n",
                     static_cast<unsigned long long>(actualWaveBytes),
                     static_cast<unsigned long long>(expectedWaveBytes));
        return false;
    }

    std::printf("[procedural-audio] PASS windAtten=%.1fdB minnaert2mm=%.0fHz/4mm=%.0fHz stiff=%.0fHz/porous=%.0fHz "
                "thunderLow=%.0f%% wavBytes=%llu\n",
                windAttenuationDecibels, smallBubbleMetrics.peakFrequencyHertz, largeBubbleMetrics.peakFrequencyHertz,
                stiffMetrics.spectralCentroidHertz, porousMetrics.spectralCentroidHertz,
                distantThunderMetrics.lowBandEnergyRatio * 100.0, static_cast<unsigned long long>(actualWaveBytes));
    return true;
}

} // namespace derivean::engine::test
