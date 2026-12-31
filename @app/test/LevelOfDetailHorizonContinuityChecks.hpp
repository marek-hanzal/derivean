// GPU regression checks for Issue #653 (Band A <-> Band B <-> Band C horizon visibility, LOD continuity, and Band B/C
// detail richness): verifies on Seed 42 (4.568 Gyr, L6, 40.46S 72.43W) that Band B gentle valleys have non-flat
// multi-scale PBR/tonal detail, Band B steep bedrock has analytical normal/curvature/fracture relief, distant horizon
// towers persist across +0/+50/+100 m fly-in without Nyquist eruption, and Band A<->B handoff stays seamless.
#pragma once

#include "SdfGeometricIntegrityMetrics.hpp"
#include "TerrainPolishMetrics.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet/service/PlanetControl.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::application::test {
struct BandBDetailRichnessMetrics {
    std::uint32_t gentleBandBPixelCount = 0U;
    double gentleMeanLuminanceGradient = 0.0;
    std::uint32_t steepBandBPixelCount = 0U;
    double steepMeanLuminanceGradient = 0.0;
    double steepMeanNormalNeighborDelta = 0.0;
    double steepActiveCurvatureFraction = 0.0;
    double steepActiveFractureFraction = 0.0;
};

[[nodiscard]] inline BandBDetailRichnessMetrics analyzeBandBDetailRichness(
    const SDL_Surface& surface, const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples,
    const std::vector<float>& deviceDepths, std::uint32_t widthPixels, std::uint32_t heightPixels,
    glm::vec3 radialUpUnit) noexcept {
    BandBDetailRichnessMetrics metrics{};
    if (resolvedSamples.size() != static_cast<std::size_t>(widthPixels) * heightPixels ||
        deviceDepths.size() != resolvedSamples.size()) {
        return metrics;
    }
    double gentleLuminanceGradientSum = 0.0;
    double steepLuminanceGradientSum = 0.0;
    double steepNormalDeltaSum = 0.0;
    std::uint32_t steepCurvatureActiveCount = 0U;
    std::uint32_t steepFractureActiveCount = 0U;
    for (std::uint32_t coordinateY = 1U; coordinateY + 1U < heightPixels; ++coordinateY) {
        for (std::uint32_t coordinateX = 1U; coordinateX + 1U < widthPixels; ++coordinateX) {
            const std::size_t index =
                static_cast<std::size_t>(coordinateY) * widthPixels + static_cast<std::size_t>(coordinateX);
            const std::size_t rightIndex = index + 1U;
            const std::size_t downIndex = index + widthPixels;
            if (unpackResolvedChannelIdentifier(resolvedSamples[index]) != 1U ||
                unpackResolvedChannelIdentifier(resolvedSamples[rightIndex]) != 1U ||
                unpackResolvedChannelIdentifier(resolvedSamples[downIndex]) != 1U) {
                continue;
            }
            const float centerDepth = deviceDepths[index];
            if (centerDepth <= 1.0e-7f || std::abs(deviceDepths[rightIndex] - centerDepth) > centerDepth * 0.03f ||
                std::abs(deviceDepths[downIndex] - centerDepth) > centerDepth * 0.03f) {
                continue;
            }
            const glm::vec3 normalHere = unpackOctahedralNormalWord(resolvedSamples[index].word0[0]);
            const int pixelX = static_cast<int>(coordinateX);
            const int pixelY = static_cast<int>(coordinateY);
            const double centerLuminance = readSurfacePixelLuminance(surface, pixelX, pixelY);
            const double luminanceGradient =
                std::abs(readSurfacePixelLuminance(surface, pixelX + 1, pixelY) - centerLuminance) +
                std::abs(readSurfacePixelLuminance(surface, pixelX, pixelY + 1) - centerLuminance);
            const float upwardCosine = glm::dot(normalHere, radialUpUnit);
            if (upwardCosine > 0.88f) {
                gentleLuminanceGradientSum += luminanceGradient;
                ++metrics.gentleBandBPixelCount;
            } else if (upwardCosine < 0.72f) {
                const glm::vec3 normalRight = unpackOctahedralNormalWord(resolvedSamples[rightIndex].word0[0]);
                const glm::vec3 normalDown = unpackOctahedralNormalWord(resolvedSamples[downIndex].word0[0]);
                steepNormalDeltaSum += 0.5 * static_cast<double>(glm::length(normalRight - normalHere) +
                                                                 glm::length(normalDown - normalHere));
                steepLuminanceGradientSum += luminanceGradient;
                const float curvature = engine::surfaceExplorer::decodeBinary16ToFloat(
                    static_cast<std::uint16_t>((resolvedSamples[index].word1[1] >> 16U) & 0xFFFFU));
                steepCurvatureActiveCount += (std::abs(curvature) > 0.04f) ? 1U : 0U;
                steepFractureActiveCount += (((resolvedSamples[index].word0[3] >> 16U) & 0xFFU) >= 8U) ? 1U : 0U;
                ++metrics.steepBandBPixelCount;
            }
        }
    }
    if (metrics.gentleBandBPixelCount > 0U) {
        metrics.gentleMeanLuminanceGradient =
            gentleLuminanceGradientSum / static_cast<double>(metrics.gentleBandBPixelCount);
    }
    if (metrics.steepBandBPixelCount > 0U) {
        const double steepDenominator = static_cast<double>(metrics.steepBandBPixelCount);
        metrics.steepMeanLuminanceGradient = steepLuminanceGradientSum / steepDenominator;
        metrics.steepMeanNormalNeighborDelta = steepNormalDeltaSum / steepDenominator;
        metrics.steepActiveCurvatureFraction = static_cast<double>(steepCurvatureActiveCount) / steepDenominator;
        metrics.steepActiveFractureFraction = static_cast<double>(steepFractureActiveCount) / steepDenominator;
    }
    return metrics;
}

[[nodiscard]] inline std::uint32_t countUpperHalfRightSkylineTerrainPixels(
    const std::vector<ResolvedSurfaceReadbackPixel>& resolvedSamples, std::uint32_t widthPixels,
    std::uint32_t heightPixels) noexcept {
    std::uint32_t skylineTerrainPixels = 0U;
    const std::uint32_t upperHalfLimit = (heightPixels * 46U) / 100U;
    for (std::uint32_t coordinateY = 0U; coordinateY < upperHalfLimit; ++coordinateY) {
        for (std::uint32_t coordinateX = widthPixels / 2U; coordinateX < widthPixels; ++coordinateX) {
            const std::uint32_t channel = unpackResolvedChannelIdentifier(
                resolvedSamples[static_cast<std::size_t>(coordinateY) * widthPixels + coordinateX]);
            skylineTerrainPixels += (channel == 1U || channel == 6U) ? 1U : 0U;
        }
    }
    return skylineTerrainPixels;
}

[[nodiscard]] inline bool verifyLevelOfDetailAndHorizonContinuityChecks(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const render::world::PlanetSurfaceDrawOptions& baseOptions,
    std::uint32_t widthPixels, std::uint32_t heightPixels) {
    PlanetControl control;
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42ULL;
    configuration.surfaceRefinements = 6U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 4568U;
    configuration.potentialTemperatureKelvin = 1620.0;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    bool planetReady = static_cast<bool>(control.start(configuration));
    if (planetReady) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
        planetReady = false;
        while (std::chrono::steady_clock::now() < deadline) {
            static_cast<void>(control.pollBackgroundState());
            const auto status = control.read();
            if (status.snapshot != nullptr && status.phase != engine::planetRun::Phase::running) {
                planetReady = true;
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }
    const auto siteDirection = simulation::sphere::computeDirectionFromGeographicDegrees(-40.46, -72.43);
    const bool enteredSite =
        planetReady &&
        static_cast<bool>(control.enterLocalSurface(
            core::Vector3Double{siteDirection.coordinateX, siteDirection.coordinateY, siteDirection.coordinateZ}, true,
            20.0));
    const auto relief = enteredSite ? control.surfaceState().relief : decltype(control.surfaceState().relief){};
    if (!enteredSite || relief == nullptr || relief->planetaryCells == nullptr) {
        std::fprintf(stderr, "[lod-horizon] Failed preparing Seed 42 SandboxShowcase site.\n");
        return false;
    }

    auto explorer = control.surfaceState().explorer;
    const render::world::SpaceSkyLayout skyLayout =
        makeDirectionalSunSkyLayout(glm::normalize(explorer.up * 0.78 + explorer.east * 0.45 + explorer.south * 0.42));
    auto options = baseOptions;
    options.allowProgressiveChunkStreaming = false;
    options.temporalAntialiasingEnabled = false;
    std::vector<ResolvedSurfaceReadbackPixel> resolvedSamples;
    std::vector<float> deviceDepths;

    // 1. Band B/C detail richness on elevated east overlook (valleys + steep mid-range bedrock walls).
    explorer.chartMeters = {0.0, 0.0};
    explorer.altitudeMeters = 20.0;
    explorer.yawRadians = 0.5 * std::numbers::pi;
    explorer.pitchRadians = -0.08;
    PresentedFrame::Surface overlookImage{nullptr, SDL_DestroySurface};
    for (int frameIndex = 0; frameIndex < 3; ++frameIndex) {
        overlookImage = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, *relief, skyLayout,
                                                  options, widthPixels, heightPixels);
    }
    const bool overlookReadOk =
        overlookImage && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels,
                                                        resolvedSamples, &deviceDepths);
    const BandBDetailRichnessMetrics detailMetrics =
        overlookReadOk ? analyzeBandBDetailRichness(*overlookImage, resolvedSamples, deviceDepths, widthPixels,
                                                    heightPixels, glm::vec3{0.0f, 1.0f, 0.0f})
                       : BandBDetailRichnessMetrics{};
    const BandABHandoffSeamMetrics overlookSeam =
        overlookReadOk
            ? analyzeBandABHandoffSeam(*overlookImage, resolvedSamples, deviceDepths, widthPixels, heightPixels)
            : BandABHandoffSeamMetrics{};
    const bool detailPassed =
        overlookReadOk && detailMetrics.gentleBandBPixelCount >= 10000U &&
        detailMetrics.gentleMeanLuminanceGradient >= 0.45 && detailMetrics.steepBandBPixelCount >= 2000U &&
        detailMetrics.steepMeanLuminanceGradient >= 1.80 && detailMetrics.steepMeanNormalNeighborDelta >= 0.010 &&
        detailMetrics.steepActiveCurvatureFraction >= 0.45 && detailMetrics.steepActiveFractureFraction >= 0.25 &&
        (overlookSeam.seamBoundaryPairCount < 40U ||
         (overlookSeam.meanNormalDotAcrossSeam >= 0.98 && overlookSeam.meanLinearAlbedoDeltaAcrossSeam <= 0.035));
    std::printf("[lod-horizon] bandBDetail gentle=(n=%u,lumaGrad=%.2f) steep=(n=%u,lumaGrad=%.2f,normDelta=%.4f,"
                "curvFrac=%.2f,fracFrac=%.2f) seam=(pairs=%u,dot=%.4f,albedo=%.4f) pass=%d\n",
                detailMetrics.gentleBandBPixelCount, detailMetrics.gentleMeanLuminanceGradient,
                detailMetrics.steepBandBPixelCount, detailMetrics.steepMeanLuminanceGradient,
                detailMetrics.steepMeanNormalNeighborDelta, detailMetrics.steepActiveCurvatureFraction,
                detailMetrics.steepActiveFractureFraction, overlookSeam.seamBoundaryPairCount,
                overlookSeam.meanNormalDotAcrossSeam, overlookSeam.meanLinearAlbedoDeltaAcrossSeam,
                detailPassed ? 1 : 0);

    // 2. Northward fly-in (+0/+50/+100 m): distant 500-800 m massifs persist from d0 with smooth growth & zero islands.
    std::array<std::uint32_t, 3U> skylinePixelsByStep{};
    std::uint32_t totalFloatingIslandPixels = 0U;
    double minimumApproachSeamNormalDot = 1.0;
    bool approachAllOk = true;
    constexpr std::array<double, 3U> approachDistancesMeters{0.0, 50.0, 100.0};
    for (std::size_t stepIndex = 0U; stepIndex < approachDistancesMeters.size(); ++stepIndex) {
        explorer.chartMeters = {0.0, -approachDistancesMeters[stepIndex]};
        explorer.altitudeMeters = 16.0;
        explorer.yawRadians = 0.0;
        explorer.pitchRadians = -0.04;
        PresentedFrame::Surface stepImage{nullptr, SDL_DestroySurface};
        for (int frameIndex = 0; frameIndex < 2; ++frameIndex) {
            stepImage = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, *relief, skyLayout,
                                                  options, widthPixels, heightPixels);
        }
        const bool stepReadOk =
            stepImage && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels,
                                                        resolvedSamples, &deviceDepths);
        approachAllOk &= stepReadOk;
        if (!stepReadOk) {
            break;
        }
        skylinePixelsByStep[stepIndex] =
            countUpperHalfRightSkylineTerrainPixels(resolvedSamples, widthPixels, heightPixels);
        totalFloatingIslandPixels += analyzeFloatingSkyIslands(resolvedSamples, deviceDepths, widthPixels, heightPixels)
                                         .floatingIslandPixelCount;
        const BandABHandoffSeamMetrics stepSeam =
            analyzeBandABHandoffSeam(*stepImage, resolvedSamples, deviceDepths, widthPixels, heightPixels);
        if (stepSeam.seamBoundaryPairCount >= 40U) {
            minimumApproachSeamNormalDot = std::min(minimumApproachSeamNormalDot, stepSeam.meanNormalDotAcrossSeam);
        }
    }
    const bool skylinePersisted = skylinePixelsByStep[0U] >= 25000U && skylinePixelsByStep[1U] >= 25000U &&
                                  skylinePixelsByStep[2U] >= 25000U &&
                                  skylinePixelsByStep[1U] <= skylinePixelsByStep[0U] * 2U &&
                                  skylinePixelsByStep[2U] <= skylinePixelsByStep[1U] * 2U;
    const bool approachPassed =
        approachAllOk && skylinePersisted && totalFloatingIslandPixels == 0U && minimumApproachSeamNormalDot >= 0.98;
    std::printf(
        "[lod-horizon] approachContinuity skylinePx=(d0=%u,d50=%u,d100=%u) islands=%u minSeamDot=%.4f pass=%d\n",
        skylinePixelsByStep[0U], skylinePixelsByStep[1U], skylinePixelsByStep[2U], totalFloatingIslandPixels,
        minimumApproachSeamNormalDot, approachPassed ? 1 : 0);
    return detailPassed && approachPassed;
}

} // namespace derivean::application::test
