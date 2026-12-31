// Automated GPU regression checks for Issue #654 (cliff texture fidelity, bare-rock boulder flanks on green meadows,
// and zero water screen-edge refraction smear) on Seed 42 (4.568 Gyr, L6) at 40.46S 72.43W and 11.38S 38.54W.
#pragma once

#include "CliffTextureAndWaterRefractionMetrics.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet/service/PlanetControl.hpp"

#include <SDL3/SDL_surface.h>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyCliffTextureAndWaterRefractionChecks(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, const render::world::PlanetSurfaceDrawOptions& baseOptions,
    std::uint32_t widthPixels, std::uint32_t heightPixels) {
    PlanetControl control;
    engine::planetRun::Configuration runConfiguration{};
    runConfiguration.seed = 42ULL;
    runConfiguration.surfaceRefinements = 6U;
    runConfiguration.stepCount = 4568U;
    runConfiguration.targetStep = 4568U;
    runConfiguration.potentialTemperatureKelvin = 1620.0;
    runConfiguration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    if (!control.start(runConfiguration)) {
        return false;
    }
    for (int poll = 0; poll < 6000; ++poll) {
        static_cast<void>(control.pollBackgroundState());
        if (const auto status = control.read();
            status.snapshot != nullptr && status.phase != engine::planetRun::Phase::running) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    const auto snapshot = control.read().snapshot;
    if (snapshot == nullptr) {
        return false;
    }
    const double planetRadius = snapshot->reference.meanSurfaceRadiusMeters;
    const auto renderPose = [&](double latitudeDegrees, double longitudeDegrees, double altitudeMeters,
                                double yawDegrees, double pitchRadians, const std::vector<double>& forwardSteps,
                                glm::dvec3 sunLocal) {
        const auto direction =
            simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
        PresentedFrame::Surface frame{nullptr, SDL_DestroySurface};
        const double yawRadians = yawDegrees * std::numbers::pi / 180.0;
        if (!control.enterLocalSurface(
                core::Vector3Double{direction.coordinateX, direction.coordinateY, direction.coordinateZ}, true,
                altitudeMeters, yawRadians, pitchRadians) ||
            !control.setSurfaceCruiseSpeed(50.0)) {
            return frame;
        }
        for (const double stepMeters : forwardSteps) {
            static_cast<void>(control.setSurfaceOrientation(0.0, 0.0));
            engine::surfaceExplorer::SurfaceMotion motion{.forward = 1.0, .cruiseMetersPerSecond = 50.0};
            if (!control.stepSurfaceMotion(motion, stepMeters / 50.0)) {
                return frame;
            }
        }
        static_cast<void>(control.setSurfaceOrientation(yawRadians, pitchRadians));
        const auto state = control.surfaceState();
        const glm::dvec3 sunWorld = glm::normalize(state.explorer.east * sunLocal.x + state.explorer.up * sunLocal.y +
                                                   state.explorer.south * sunLocal.z);
        auto drawOptions = baseOptions;
        drawOptions.enableThreeDimensionalSurfels = false;
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        if (depthTarget == nullptr) {
            return frame;
        }
        const float aspect = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        const auto sky = makeDirectionalSunSkyLayout(sunWorld);
        for (int index = 0; index < 4; ++index) {
            frame =
                readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                             [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                 return renderer.draw(commands, colorTarget, depthTarget, skyTextures, state.explorer,
                                                      planetRadius, aspect, sky, state.relief.get(), drawOptions);
                             });
            renderer.finishSubmission(static_cast<bool>(frame));
        }
        return frame;
    };

    std::vector<ResolvedSurfaceReadbackPixel> samples;
    std::vector<float> depths;
    const auto boulderFrame = renderPose(-40.46, -72.43, 12.0, 45.0, -0.14, {}, {0.18, 0.86, -0.46});
    const bool boulderRead = boulderFrame && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels,
                                                                            heightPixels, samples, &depths);
    const auto boulders = boulderRead
                              ? analyzeCliffAndBoulderChroma(*boulderFrame, samples, depths, widthPixels, heightPixels)
                              : CliffAndBoulderChromaMetrics{};
    const bool bouldersPassed = boulderRead && boulders.steepRockPixelCount >= 800U &&
                                boulders.flatGroundPixelCount >= 8000U && boulders.steepGreenDominantFraction <= 0.01 &&
                                boulders.steepMeanRed >= boulders.steepMeanGreen * 1.05 &&
                                boulders.flatGreenDominantFraction >= 0.20;
    std::printf("[cliff-water-654] site1/boulders steepPx=%u flatPx=%u steepGreen=%.4f flatGreen=%.4f "
                "steepRG=(%.1f,%.1f) pass=%d\n",
                boulders.steepRockPixelCount, boulders.flatGroundPixelCount, boulders.steepGreenDominantFraction,
                boulders.flatGreenDominantFraction, boulders.steepMeanRed, boulders.steepMeanGreen,
                bouldersPassed ? 1 : 0);

    const auto cliffFrame = renderPose(-40.46, -72.43, 12.0, 0.0, 0.24, {250.0, 45.0, 45.0, 45.0}, {0.14, 0.88, -0.42});
    const bool cliffRead = cliffFrame && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels,
                                                                        heightPixels, samples, &depths);
    const auto cliff = cliffRead ? analyzeCliffAndBoulderChroma(*cliffFrame, samples, depths, widthPixels, heightPixels)
                                 : CliffAndBoulderChromaMetrics{};
    const bool cliffPassed = cliffRead && cliff.steepRockPixelCount >= 2000U &&
                             cliff.steepGreenDominantFraction <= 0.005 && cliff.steepDarkBlotchFraction <= 0.02 &&
                             cliff.steepMeanFineGradient >= 1.5 && cliff.steepLuminanceStandardDeviation <= 32.0;
    std::printf("[cliff-water-654] site1/cliff_d385 steepPx=%u greenFrac=%.4f darkBlotch=%.4f meanL=%.1f stdL=%.1f "
                "fineGrad=%.2f pass=%d\n",
                cliff.steepRockPixelCount, cliff.steepGreenDominantFraction, cliff.steepDarkBlotchFraction,
                cliff.steepMeanLuminance, cliff.steepLuminanceStandardDeviation, cliff.steepMeanFineGradient,
                cliffPassed ? 1 : 0);

    const auto poolFrame = renderPose(-11.38, -38.5386, 3.6, 45.0, -0.45, {}, {0.20, 0.85, -0.48});
    const auto coastFrame = renderPose(-12.00, -32.80, 1.5, 270.0, -0.40, {}, {0.22, 0.84, -0.49});
    const auto poolEdge = poolFrame ? analyzeWaterScreenEdgeRefraction(*poolFrame) : WaterEdgeRefractionMetrics{};
    const auto coastEdge = coastFrame ? analyzeWaterScreenEdgeRefraction(*coastFrame) : WaterEdgeRefractionMetrics{};
    const bool waterPassed = poolFrame && coastFrame && poolEdge.bottomSmearFraction <= 0.10 &&
                             poolEdge.sideSmearFraction <= 0.10 && poolEdge.bottomMaximumSeamSpike < 4.5 &&
                             poolEdge.sideMaximumSeamSpike < 4.5 && coastEdge.bottomSmearFraction <= 0.10 &&
                             coastEdge.sideSmearFraction <= 0.10 && coastEdge.bottomMaximumSeamSpike < 4.5 &&
                             coastEdge.sideMaximumSeamSpike < 4.5;
    std::printf("[cliff-water-654] site2/water_edges pool=(bottomSmear=%.3f sideSmear=%.3f bottomSpike=%.2f "
                "sideSpike=%.2f) coast=(bottomSmear=%.3f sideSmear=%.3f bottomSpike=%.2f sideSpike=%.2f) pass=%d\n",
                poolEdge.bottomSmearFraction, poolEdge.sideSmearFraction, poolEdge.bottomMaximumSeamSpike,
                poolEdge.sideMaximumSeamSpike, coastEdge.bottomSmearFraction, coastEdge.sideSmearFraction,
                coastEdge.bottomMaximumSeamSpike, coastEdge.sideMaximumSeamSpike, waterPassed ? 1 : 0);
    return bouldersPassed && cliffPassed && waterPassed;
}

} // namespace derivean::application::test
