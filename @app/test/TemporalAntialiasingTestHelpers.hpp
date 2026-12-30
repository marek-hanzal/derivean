#pragma once

#include "SurfaceLightingFixtures.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"

#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "camera/fn/CameraOperations.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerFlightStep.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "temporal-antialiasing/fn/HaltonSubPixelJitter.hpp"
#include "world/fn/ComputeAtmosphericOpticalUniforms.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <vector>

namespace derivean::application::test::temporalTest {

struct SurfaceImageQualityMetrics {
    double meanLuminance = 0.0;
    double meanGradientMagnitude = 0.0;
    double highFrequencyLaplacianEnergy = 0.0;
    std::size_t sampledPixelCount = 0U;
};

[[nodiscard]] inline render::world::AtmosphericOpticalUniforms buildTemporalTestEarthAtmosphereOptics() noexcept {
    simulation::atmosphereState::PlanetAtmosphereState atmosphere{};
    atmosphere.surfacePressurePascals = 101'325.0;
    atmosphere.nitrogenPartialPressurePascals = 78'084.0;
    atmosphere.oxygenPartialPressurePascals = 20'946.0;
    atmosphere.waterVaporPartialPressurePascals = 1'200.0;
    atmosphere.carbonDioxidePartialPressurePascals = 40.0;
    atmosphere.meanMolarMassKilogramsPerMole = 0.02896;
    atmosphere.scaleHeightMeters = 8'400.0;
    atmosphere.ozoneColumnDobsonUnits = 300.0;
    atmosphere.steamSaturationFraction = 0.42;
    return render::world::computeAtmosphericOpticalUniformsFromPlanet(atmosphere, 9.81, 290.0);
}

[[nodiscard]] inline engine::surfaceExplorer::SurfaceExplorer makeTemporalTestExplorer() noexcept {
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(glm::dvec3{0.60, 0.48, 0.64});
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    explorer.flying = true;
    return explorer;
}

[[nodiscard]] inline double sampleRgb24Luminance(const SDL_Surface& surface, int pixelX, int pixelY) noexcept {
    const auto* row = static_cast<const std::uint8_t*>(surface.pixels) + pixelY * surface.pitch;
    const double red = static_cast<double>(row[pixelX * 3 + 0]);
    const double green = static_cast<double>(row[pixelX * 3 + 1]);
    const double blue = static_cast<double>(row[pixelX * 3 + 2]);
    return 0.2126 * red + 0.7152 * green + 0.0722 * blue;
}

[[nodiscard]] inline SurfaceImageQualityMetrics measureSurfaceImageMetrics(const SDL_Surface& surface, int startX,
                                                                           int startY, int width, int height) noexcept {
    SurfaceImageQualityMetrics metrics{};
    const int endX = std::min(startX + width, surface.w - 1);
    const int endY = std::min(startY + height, surface.h - 1);
    const int clampedStartX = std::max(startX, 1);
    const int clampedStartY = std::max(startY, 1);
    for (int pixelY = clampedStartY; pixelY < endY; ++pixelY) {
        for (int pixelX = clampedStartX; pixelX < endX; ++pixelX) {
            const double center = sampleRgb24Luminance(surface, pixelX, pixelY);
            const double right = sampleRgb24Luminance(surface, pixelX + 1, pixelY);
            const double left = sampleRgb24Luminance(surface, pixelX - 1, pixelY);
            const double down = sampleRgb24Luminance(surface, pixelX, pixelY + 1);
            const double up = sampleRgb24Luminance(surface, pixelX, pixelY - 1);
            metrics.meanLuminance += center;
            metrics.meanGradientMagnitude += std::abs(right - center) + std::abs(down - center);
            const double laplacian = 4.0 * center - (left + right + up + down);
            metrics.highFrequencyLaplacianEnergy += laplacian * laplacian;
            ++metrics.sampledPixelCount;
        }
    }
    if (metrics.sampledPixelCount > 0U) {
        const double inverseCount = 1.0 / static_cast<double>(metrics.sampledPixelCount);
        metrics.meanLuminance *= inverseCount;
        metrics.meanGradientMagnitude *= inverseCount;
        metrics.highFrequencyLaplacianEnergy *= inverseCount;
    }
    return metrics;
}

[[nodiscard]] inline double measureMeanAbsoluteLuminanceDifference(const SDL_Surface& first,
                                                                   const SDL_Surface& second) noexcept {
    if (first.w != second.w || first.h != second.h || first.w <= 0 || first.h <= 0) {
        return 1.0e9;
    }
    double sum = 0.0;
    for (int pixelY = 0; pixelY < first.h; ++pixelY) {
        for (int pixelX = 0; pixelX < first.w; ++pixelX) {
            sum += std::abs(sampleRgb24Luminance(first, pixelX, pixelY) - sampleRgb24Luminance(second, pixelX, pixelY));
        }
    }
    return sum / static_cast<double>(static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h));
}

[[nodiscard]] inline bool verifyHaltonAndChartReanchorContinuityMath() noexcept {
    using namespace render::temporalAntialiasing;

    const glm::vec2 resetJitter = computeHaltonSubPixelJitterPixels(0U, true);
    if (resetJitter.x != 0.0f || resetJitter.y != 0.0f) {
        std::fprintf(stderr, "[temporal-aa] Frame 0 reset jitter must be exact (0, 0)\n");
        return false;
    }
    glm::vec2 meanJitter{0.0f, 0.0f};
    std::vector<glm::vec2> phases;
    phases.reserve(temporalAntialiasingHaltonPhaseCount);
    for (std::uint32_t phaseIndex = 0U; phaseIndex < temporalAntialiasingHaltonPhaseCount; ++phaseIndex) {
        const glm::vec2 sample = computeHaltonSubPixelJitterPixels(phaseIndex, false);
        if (sample.x < -0.5f || sample.x > 0.5f || sample.y < -0.5f || sample.y > 0.5f) {
            std::fprintf(stderr, "[temporal-aa] Halton phase %u out of [-0.5, 0.5] bounds\n", phaseIndex);
            return false;
        }
        for (const glm::vec2& existing : phases) {
            if (glm::length(sample - existing) < 1.0e-4f) {
                std::fprintf(stderr, "[temporal-aa] duplicate Halton phase %u\n", phaseIndex);
                return false;
            }
        }
        phases.push_back(sample);
        meanJitter += sample;
    }
    meanJitter /= static_cast<float>(temporalAntialiasingHaltonPhaseCount);
    if (std::abs(meanJitter.x) > 0.12f || std::abs(meanJitter.y) > 0.12f) {
        std::fprintf(stderr, "[temporal-aa] Halton sequence mean biased: (%.4f, %.4f)\n", meanJitter.x, meanJitter.y);
        return false;
    }

    // Verify exact sub-pixel continuity across a 16.384 km local tangent chart re-anchor!
    constexpr double radiusMeters = 6'371'000.0;
    constexpr float verticalFieldOfViewRadians = 1.08210414f;
    constexpr float aspectRatio = 16.0f / 9.0f;
    constexpr float nearPlaneMeters = 0.06f;
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    engine::surfaceExplorer::SurfaceExplorer beforeExplorer = makeTemporalTestExplorer();
    beforeExplorer.chartMeters = {engine::surfaceExplorer::reanchorDistanceMeters + 128.0, 240.0};
    beforeExplorer.altitudeMeters = 60.0;
    beforeExplorer.yawRadians = 0.72;
    beforeExplorer.pitchRadians = -0.18;
    const auto beforeView = engine::surfaceExplorer::readSurfaceExplorerView(beforeExplorer, radiusMeters, nullptr);
    const glm::dvec3 beforeViewUp = glm::cross(beforeView.right, beforeView.look);

    engine::surfaceExplorer::SurfaceExplorer afterExplorer = beforeExplorer;
    const bool reanchored = engine::surfaceExplorer::reanchorSurfaceExplorer(afterExplorer, radiusMeters, nullptr);
    const auto afterView = engine::surfaceExplorer::readSurfaceExplorerView(afterExplorer, radiusMeters, nullptr);
    const glm::dvec3 afterViewUp = glm::cross(afterView.right, afterView.look);

    const TemporalAntialiasingCameraSnapshot beforeSnapshot{
        .valid = true,
        .planetSeed = 42U,
        .sourceRunIdentity = 1U,
        .landingGeneration = 1U,
        .planetRadiusMeters = radiusMeters,
        .chartEastAxis = beforeExplorer.east,
        .chartUpAxis = beforeExplorer.up,
        .chartSouthAxis = beforeExplorer.south,
        .eyeProjectedChartMeters = beforeView.eyeMeters,
        .cameraLookUnit = beforeView.look,
        .cameraViewUpUnit = beforeViewUp,
        .verticalFieldOfViewRadians = verticalFieldOfViewRadians,
        .aspectRatio = aspectRatio,
        .nearPlaneMeters = nearPlaneMeters,
        .farPlaneMeters = farPlaneMeters,
        .targetWidthPixels = 2560U,
        .targetHeightPixels = 1440U,
    };
    TemporalAntialiasingCameraSnapshot afterSnapshot = beforeSnapshot;
    afterSnapshot.chartEastAxis = afterExplorer.east;
    afterSnapshot.chartUpAxis = afterExplorer.up;
    afterSnapshot.chartSouthAxis = afterExplorer.south;
    afterSnapshot.eyeProjectedChartMeters = afterView.eyeMeters;
    afterSnapshot.cameraLookUnit = afterView.look;
    afterSnapshot.cameraViewUpUnit = afterViewUp;

    if (!reanchored || shouldResetTemporalHistory(beforeSnapshot, afterSnapshot)) {
        std::fprintf(stderr, "[temporal-aa] chart re-anchor must preserve temporal history (reanchored=%d)\n",
                     reanchored ? 1 : 0);
        return false;
    }

    const glm::mat4 reprojectedMatrix =
        buildPreviousUnjitteredViewProjectionInCurrentChart(beforeSnapshot, afterSnapshot);
    const glm::mat4 currentUnjitteredMatrix =
        engine::camera::computeReversedZProjectionMatrix(verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters,
                                                         farPlaneMeters) *
        glm::lookAt(glm::vec3{0.0f}, glm::vec3(afterView.look), glm::vec3(afterViewUp));
    const glm::vec3 testOffsets[]{
        glm::vec3(afterView.look * 15.0 + afterView.right * 3.0),
        glm::vec3(afterView.look * 180.0 - afterViewUp * 25.0 + afterView.right * 40.0),
        glm::vec3(afterView.look * 4500.0 + afterView.right * 900.0),
    };
    for (const glm::vec3& offset : testOffsets) {
        const glm::vec4 currentClip = currentUnjitteredMatrix * glm::vec4{offset, 1.0f};
        const glm::vec4 previousClip = reprojectedMatrix * glm::vec4{offset, 1.0f};
        const glm::vec2 currentNormalizedDevice = glm::vec2(currentClip) / currentClip.w;
        const glm::vec2 previousNormalizedDevice = glm::vec2(previousClip) / previousClip.w;
        if (glm::length(previousNormalizedDevice - currentNormalizedDevice) > 1.5e-4f) {
            std::fprintf(stderr, "[temporal-aa] re-anchor reprojection drift=%.6f NDC\n",
                         glm::length(previousNormalizedDevice - currentNormalizedDevice));
            return false;
        }
    }
    const glm::vec4 currentSkyClip = currentUnjitteredMatrix * glm::vec4{glm::vec3(afterView.look), 0.0f};
    const glm::vec4 previousSkyClip = reprojectedMatrix * glm::vec4{glm::vec3(afterView.look), 0.0f};
    if (glm::length(glm::vec2(previousSkyClip) / previousSkyClip.w - glm::vec2(currentSkyClip) / currentSkyClip.w) >
        1.5e-4f) {
        std::fprintf(stderr, "[temporal-aa] sky direction re-anchor reprojection drift too high\n");
        return false;
    }

    // Verify teleport (> 500 m) triggers clean history reset.
    TemporalAntialiasingCameraSnapshot teleportedSnapshot = afterSnapshot;
    teleportedSnapshot.eyeProjectedChartMeters += glm::dvec3{1200.0, 0.0, 0.0};
    if (!shouldResetTemporalHistory(afterSnapshot, teleportedSnapshot)) {
        std::fprintf(stderr, "[temporal-aa] 1200 m teleport failed to trigger history reset\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test::temporalTest
