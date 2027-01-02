#pragma once

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"
#include "performance-benchmark/fn/ResolveSeed42RouteAnchor.hpp"
#include "performance-benchmark/schema/BenchmarkConfiguration.hpp"
#include "performance-benchmark/schema/BenchmarkReport.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <expected>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <string>
#include <thread>

namespace derivean::application::benchmark {

// Prepared starting camera orientation and world state after Seed 42 initialization and deterministic warmup.
struct PreparedBenchmarkScene {
    double initialYawRadians = 0.0;
};

namespace detail {

[[nodiscard]] inline bool waitForPlanetPaused(PlanetControl& planet, int timeoutSeconds) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(timeoutSeconds);
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot != nullptr) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    return false;
}

} // namespace detail

// Initializes Seed 42 (or explicit archive), lands at the deterministic coastal anchor, and warms up GPU P-states,
// progressive caches, and initial live-time surface flow/wave state prior to frame 0.
[[nodiscard]] inline std::expected<PreparedBenchmarkScene, std::string> prepareAndWarmupSeed42BenchmarkScene(
    render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktopHud, PresentedFrame& presentedFrame,
    DesktopScene& scene, const BenchmarkConfiguration& configuration, BenchmarkReport& reportInOut) {
    const auto startupStarted = std::chrono::steady_clock::now();

    if (configuration.archivePath.has_value()) {
        reportInOut.planetInitializationMode = "ArchiveCheckpoint";
        auto loaded = scene.planet.loadPlanetArchive(PlanetStorageTarget{.archivePath = *configuration.archivePath});
        if (!loaded) {
            return std::unexpected("Failed loading benchmark planet archive: " + loaded.error());
        }
    } else {
        reportInOut.planetInitializationMode = "SandboxShowcase";
        engine::planetRun::Configuration planetConfiguration{};
        planetConfiguration.seed = configuration.planetSeed;
        planetConfiguration.surfaceRefinements = configuration.surfaceRefinements;
        planetConfiguration.stepCount = benchmarkPlanetStepCount;
        planetConfiguration.targetStep = benchmarkPlanetTargetStep;
        planetConfiguration.potentialTemperatureKelvin = benchmarkMantlePotentialTemperatureKelvin;
        planetConfiguration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
        if (!scene.planet.start(planetConfiguration) || !detail::waitForPlanetPaused(scene.planet, 60)) {
            return std::unexpected("Failed initializing Seed 42 benchmark planet.");
        }
    }

    if (auto daylightResult = scene.planet.setDaylight(true); !daylightResult) {
        return std::unexpected("Failed enabling planetary daylight: " + daylightResult.error());
    }
    const auto prepared = scene.planet.prepare(false);
    const auto snapshot = scene.planet.read().snapshot;
    if (!prepared || !(*prepared) || !snapshot) {
        return std::unexpected("Failed preparing initial Seed 42 benchmark snapshot.");
    }

    const auto sunVector = (*prepared)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
    const Seed42RouteAnchor routeAnchor = resolveSeed42RouteAnchor(*snapshot, sunDirectionUnit);
    if (!routeAnchor.valid) {
        return std::unexpected("Could not resolve a deterministic Seed 42 landing anchor.");
    }
    reportInOut.routeStartLatitudeDegrees = routeAnchor.latitudeDegrees;
    reportInOut.routeStartLongitudeDegrees = routeAnchor.longitudeDegrees;
    reportInOut.routeStartWaterDepthMeters = routeAnchor.waterDepthMeters;

    if (auto landResult = scene.planet.enterLocalSurface(routeAnchor.landingDirectionUnit, true, 18.0, 0.0, -0.18);
        !landResult) {
        return std::unexpected("Failed entering 3D local surface: " + landResult.error());
    }
    const auto& explorer = scene.planet.surfaceState().explorer;
    const double initialYawRadians = std::atan2(glm::dot(routeAnchor.lookDirectionUnit, explorer.east),
                                                -glm::dot(routeAnchor.lookDirectionUnit, explorer.south));
    if (auto orientResult = scene.planet.setSurfaceOrientation(initialYawRadians, -0.18); !orientResult) {
        return std::unexpected("Failed setting initial benchmark camera orientation: " + orientResult.error());
    }
    if (auto speedResult = scene.planet.setSurfaceCruiseSpeed(18.0); !speedResult) {
        return std::unexpected("Failed setting initial benchmark cruise speed: " + speedResult.error());
    }

    reportInOut.startupMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startupStarted).count();

    const auto warmupStarted = std::chrono::steady_clock::now();
    // Warm up PSOs, progressive Band A/Meso/PBR caches, and GPU dynamic P-state clocks at the fixed initial pose
    // without advancing live simulation time so frame 0 starts bit-identically across runs.
    const std::uint32_t maximumWarmupFrames =
        configuration.warmupFrameCount > 0U ? std::max(configuration.warmupFrameCount, benchmarkMaximumWarmupFrameCount)
                                            : 0U;
    for (std::uint32_t warmupIndex = 0U; warmupIndex < maximumWarmupFrames; ++warmupIndex) {
        if (drawDesktop(graphicsDevice, desktopHud, &presentedFrame, &scene) != DesktopFrameResult::Complete) {
            return std::unexpected("Warmup drawDesktop frame failed.");
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const double warmupElapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - warmupStarted).count();
        const bool minimumFramesReached = (warmupIndex + 1U) >= configuration.warmupFrameCount;
        const bool gpuClocksSettled = warmupElapsedMilliseconds >= benchmarkMinimumGpuClockWarmupMilliseconds;
        if (minimumFramesReached && gpuClocksSettled && !scene.surfaceRenderer.hasPendingProgressiveChunks()) {
            break;
        }
    }
    // Run a fixed 4-frame live-time warmup so ocean wave fields and surface flow caches initialize deterministically.
    if (configuration.warmupFrameCount > 0U) {
        constexpr std::uint32_t deterministicLiveWarmupFrameCount = 4U;
        for (std::uint32_t liveWarmupIndex = 0U; liveWarmupIndex < deterministicLiveWarmupFrameCount;
             ++liveWarmupIndex) {
            if (auto liveStep = scene.planet.stepSurfaceLiveTime(benchmarkRouteStepDeltaSeconds); !liveStep) {
                return std::unexpected("Warmup live-time step failed: " + liveStep.error());
            }
            if (drawDesktop(graphicsDevice, desktopHud, &presentedFrame, &scene) != DesktopFrameResult::Complete) {
                return std::unexpected("Warmup live-time drawDesktop frame failed.");
            }
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
    }
    reportInOut.warmupMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - warmupStarted).count();
    return PreparedBenchmarkScene{.initialYawRadians = initialYawRadians};
}

} // namespace derivean::application::benchmark
