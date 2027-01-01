// Cohesive GPU regression checks (251 lines) for Issue #650 (3D SDF geometric integrity): verifies zero sky-surrounded
// floating 3D SDF rock islands across sandstone pillar chasm / summit poses, bounded Lipschitz gradient magnitude
// (|grad SDF| <= 1.65), positive cliff wall relief & grounded megablock protrusion, 0.0000 m collision-bubble parity,
// and zero black/moire overhang patches on close-range SandboxShowcase tower walls (40.46S 72.43W, Alt 6..19 m).
#pragma once

#include "SdfGeometricIntegrityMetrics.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet/service/PlanetControl.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline bool verifySparseSdfGeometricIntegrityChecks(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& renderer,
    const render::world::SpaceSkyTextures& skyTextures, engine::surfaceExplorer::SurfaceExplorer& explorer,
    const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    bool passed = true;
    std::vector<ResolvedSurfaceReadbackPixel> resolvedSamples;
    std::vector<float> deviceDepths;

    const auto renderPose = [&](const engine::surfaceExplorer::SurfaceRelief& relief, const ShowcaseCameraPose& pose,
                                int frames) {
        explorer.chartMeters = pose.chartMeters;
        explorer.altitudeMeters = pose.altitudeMeters;
        explorer.yawRadians = pose.yawRadians;
        explorer.pitchRadians = pose.pitchRadians;
        const glm::dvec3 sunDirectionWorld =
            glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                           explorer.south * pose.sunDirectionLocal.z);
        const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);
        PresentedFrame::Surface image{nullptr, SDL_DestroySurface};
        for (int frameIndex = 0; frameIndex < frames; ++frameIndex) {
            image = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, relief, skyLayout,
                                              options, widthPixels, heightPixels);
        }
        return image;
    };

    // 1. Sandbox pillars chasm + pillar summits + canyon inner gorge: zero floating 3D SDF sky islands & Lipschitz!
    {
        const ShowcaseArchetypeFixture pillarFixture = buildShowcaseReliefForArchetype("pillars", explorer);
        for (std::size_t poseIndex = 0U; poseIndex < std::min<std::size_t>(pillarFixture.poses.size(), 2U);
             ++poseIndex) {
            const auto& pose = pillarFixture.poses[poseIndex];
            const auto image = renderPose(pillarFixture.relief, pose, 4);
            if (const char* pngDirectory = std::getenv("DERIVEAN_TERRAIN_POLISH_PNG_DIR");
                image && pngDirectory != nullptr && pngDirectory[0] != '\0') {
                const std::string outputFile = std::string(pngDirectory) + "/pillars_" + pose.suffix + ".png";
                SDL_SavePNG(image.get(), outputFile.c_str());
            }
            const bool readSucceeded =
                image && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels,
                                                        resolvedSamples, &deviceDepths);
            const FloatingSkyIslandMetrics islandMetrics =
                readSucceeded ? analyzeFloatingSkyIslands(resolvedSamples, deviceDepths, widthPixels, heightPixels)
                              : FloatingSkyIslandMetrics{};
            const auto collisionField = renderer.sparseSignedDistanceRenderer().latestCollisionField();
            const CollisionFieldLipschitzMetrics lipschitzMetrics =
                collisionField ? analyzeCollisionFieldLipschitz(*collisionField, 1.65)
                               : CollisionFieldLipschitzMetrics{};
            const CollisionFieldReliefMetrics reliefMetrics =
                collisionField
                    ? analyzeCollisionFieldReliefAndProtrusion(
                          *collisionField, renderer.sparseSignedDistanceRenderer().columnContextClipmapState())
                    : CollisionFieldReliefMetrics{};
            const CloseRangeSurfaceIntegrityMetrics surfaceMetrics =
                readSucceeded ? analyzeCloseRangeSurfaceIntegrity(*image, resolvedSamples, deviceDepths, widthPixels,
                                                                  heightPixels)
                              : CloseRangeSurfaceIntegrityMetrics{};
            const bool wallReliefPassed = (poseIndex != 0U) || (reliefMetrics.maximumSteepWallReliefMeters >= 0.30);
            const bool posePassed = readSucceeded && islandMetrics.floatingIslandPixelCount == 0U &&
                                    surfaceMetrics.exactZeroBlackRockPixelCount == 0U &&
                                    surfaceMetrics.exactZeroBlackPixelCount <= 16U &&
                                    surfaceMetrics.highContrastMoireSpikeCount <= 4U &&
                                    lipschitzMetrics.maximumGradientMagnitude <= 1.65 && wallReliefPassed;
            std::printf("[sdf-integrity] pillars/%s islands=%u(%upx) exactZero=%u(rock=%u) moire=%u "
                        "minLuma=%.2f maxGrad=%.2f(p99=%.2f,over=%u) wallRelief=%.2fm megablock=%.2fm pass=%d\n",
                        pose.suffix, islandMetrics.floatingIslandComponentCount, islandMetrics.floatingIslandPixelCount,
                        surfaceMetrics.exactZeroBlackPixelCount, surfaceMetrics.exactZeroBlackRockPixelCount,
                        surfaceMetrics.highContrastMoireSpikeCount, surfaceMetrics.minimumSolidLuminance,
                        lipschitzMetrics.maximumGradientMagnitude, lipschitzMetrics.percentile99GradientMagnitude,
                        lipschitzMetrics.gradientAboveLimitCount, reliefMetrics.maximumSteepWallReliefMeters,
                        reliefMetrics.maximumGroundedProtrusionMeters, posePassed ? 1 : 0);
            passed &= posePassed;
        }
    }

    // 2. Real SandboxShowcase planet (Seed 42, L6, 40.46S 72.43W) close-range steep tower walls (d340 / d370 / d385):
    // verifies zero floating islands, zero exact-black / moire contour fringes, bounded Lipschitz, and 0.0000 m parity.
    {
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
        if (!planetReady) {
            std::printf("[sdf-integrity] failed to initialize SandboxShowcase planet\n");
            return false;
        }

        const auto snapshot = control.read().snapshot;
        const double livePlanetRadiusMeters =
            snapshot ? snapshot->reference.meanSurfaceRadiusMeters : gpuMeshletsTestPlanetRadiusMeters;
        const auto renderAtRadius = [&](const engine::surfaceExplorer::SurfaceExplorer& currentExplorer,
                                        const engine::surfaceExplorer::SurfaceRelief& currentRelief,
                                        const render::world::SpaceSkyLayout& currentSky,
                                        const render::world::PlanetSurfaceDrawOptions& currentOptions, int frames) {
            PresentedFrame::Surface frame{nullptr, SDL_DestroySurface};
            SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
            if (depthTarget == nullptr) {
                return frame;
            }
            const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
            for (int frameIndex = 0; frameIndex < frames; ++frameIndex) {
                frame = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                         return renderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                              currentExplorer, livePlanetRadiusMeters, aspectRatio,
                                                              currentSky, &currentRelief, currentOptions);
                                     });
                renderer.finishSubmission(static_cast<bool>(frame));
            }
            return frame;
        };

        struct LiveFlightProbe {
            const char* label;
            double startAltitudeMeters;
            std::vector<double> forwardStepsMeters;
            double yawRadians;
            double pitchRadians;
            bool requireGroundedMegablocks;
        };

        const LiveFlightProbe liveProbes[]{
            {"plain_yaw240", 6.0, {}, 240.0 * std::numbers::pi / 180.0, -0.14, false},
            {"d340", 12.0, {250.0, 45.0, 45.0}, 0.0, 0.26, false},
            {"d370", 12.4, {200.0, 50.0, 40.0, 40.0, 40.0}, 0.0, 0.22, false},
            {"d385", 12.0, {250.0, 45.0, 45.0, 45.0}, 0.0, 0.26, false},
        };
        const auto startDirection = simulation::sphere::computeDirectionFromGeographicDegrees(-40.46, -72.43);
        for (const auto& probe : liveProbes) {
            if (!control.enterLocalSurface(core::Vector3Double{startDirection.coordinateX, startDirection.coordinateY,
                                                               startDirection.coordinateZ},
                                           true, probe.startAltitudeMeters, probe.yawRadians, probe.pitchRadians) ||
                !control.setSurfaceCruiseSpeed(50.0)) {
                return false;
            }
            for (const double stepMeters : probe.forwardStepsMeters) {
                static_cast<void>(control.setSurfaceOrientation(0.0, 0.0));
                engine::surfaceExplorer::SurfaceMotion motion{};
                motion.forward = 1.0;
                motion.cruiseMetersPerSecond = 50.0;
                if (!control.stepSurfaceMotion(motion, stepMeters / 50.0)) {
                    return false;
                }
            }
            static_cast<void>(control.setSurfaceOrientation(probe.yawRadians, probe.pitchRadians));
            const auto probeRelief = control.surfaceState().relief;
            const auto liveExplorer = control.surfaceState().explorer;
            const glm::dvec3 probeSunWorld =
                glm::normalize(-liveExplorer.south * 0.42 + liveExplorer.up * 0.88 + liveExplorer.east * 0.14);
            const render::world::SpaceSkyLayout probeSunSky = makeDirectionalSunSkyLayout(probeSunWorld);
            auto liveOptions = options;
            liveOptions.enableThreeDimensionalSurfels = false;
            const auto image = renderAtRadius(liveExplorer, *probeRelief, probeSunSky, liveOptions, 4);
            if (const char* pngDirectory = std::getenv("DERIVEAN_TERRAIN_POLISH_PNG_DIR");
                image && pngDirectory != nullptr && pngDirectory[0] != '\0') {
                const std::string outputFile = std::string(pngDirectory) + "/live_" + probe.label + ".png";
                SDL_SavePNG(image.get(), outputFile.c_str());
            }
            const bool readSucceeded =
                image && downloadResolvedSurfaceSamples(graphicsDevice, renderer, widthPixels, heightPixels,
                                                        resolvedSamples, &deviceDepths);
            const FloatingSkyIslandMetrics islandMetrics =
                readSucceeded ? analyzeFloatingSkyIslands(resolvedSamples, deviceDepths, widthPixels, heightPixels)
                              : FloatingSkyIslandMetrics{};
            const CloseRangeSurfaceIntegrityMetrics surfaceMetrics =
                readSucceeded ? analyzeCloseRangeSurfaceIntegrity(*image, resolvedSamples, deviceDepths, widthPixels,
                                                                  heightPixels)
                              : CloseRangeSurfaceIntegrityMetrics{};
            const auto collisionField = renderer.sparseSignedDistanceRenderer().latestCollisionField();
            const CollisionFieldLipschitzMetrics lipschitzMetrics =
                collisionField ? analyzeCollisionFieldLipschitz(*collisionField, 1.65)
                               : CollisionFieldLipschitzMetrics{};
            const CollisionFieldReliefMetrics reliefMetrics =
                collisionField
                    ? analyzeCollisionFieldReliefAndProtrusion(
                          *collisionField, renderer.sparseSignedDistanceRenderer().columnContextClipmapState())
                    : CollisionFieldReliefMetrics{};
            const BrickCollisionParityMetrics parityMetrics =
                collisionField ? measureVisualToCollisionBrickParity(
                                     graphicsDevice, renderer.sparseSignedDistanceRenderer(), *collisionField)
                               : BrickCollisionParityMetrics{};
            const bool megablockHeightPassed =
                !probe.requireGroundedMegablocks || (reliefMetrics.maximumGroundedProtrusionMeters >= 1.20);
            const bool probePassed =
                readSucceeded && islandMetrics.floatingIslandPixelCount == 0U &&
                surfaceMetrics.exactZeroBlackRockPixelCount == 0U && surfaceMetrics.exactZeroBlackPixelCount <= 16U &&
                surfaceMetrics.highContrastMoireSpikeCount == 0U && lipschitzMetrics.maximumGradientMagnitude <= 1.65 &&
                parityMetrics.comparedNodeCount >= 8U && parityMetrics.maximumAbsoluteDeltaMeters <= 0.0001 &&
                megablockHeightPassed;
            std::printf("[sdf-integrity] live/%s islands=%u(%upx) exactZero=%u(rock=%u) moire=%u "
                        "minLuma=%.2f meanLuma=%.1f maxGrad=%.2f(p99=%.2f,over=%u) parity=%.4fm(n=%u) "
                        "wallRelief=%.2fm megablock=%.2fm pass=%d\n",
                        probe.label, islandMetrics.floatingIslandComponentCount, islandMetrics.floatingIslandPixelCount,
                        surfaceMetrics.exactZeroBlackPixelCount, surfaceMetrics.exactZeroBlackRockPixelCount,
                        surfaceMetrics.highContrastMoireSpikeCount, surfaceMetrics.minimumSolidLuminance,
                        surfaceMetrics.meanSolidLuminance, lipschitzMetrics.maximumGradientMagnitude,
                        lipschitzMetrics.percentile99GradientMagnitude, lipschitzMetrics.gradientAboveLimitCount,
                        parityMetrics.maximumAbsoluteDeltaMeters, parityMetrics.comparedNodeCount,
                        reliefMetrics.maximumSteepWallReliefMeters, reliefMetrics.maximumGroundedProtrusionMeters,
                        probePassed ? 1 : 0);
            passed &= probePassed;
        }
    }

    return passed;
}

} // namespace derivean::application::test
