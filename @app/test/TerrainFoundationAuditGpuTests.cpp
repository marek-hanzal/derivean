#include "GpuContractTests.hpp"
#include "TerrainFoundationMetrics.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet/service/PlanetControl.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool waitFoundationPlanetPaused(PlanetControl& planet, int timeoutSeconds) {
    const auto started = std::chrono::steady_clock::now();
    const auto deadline = started + std::chrono::seconds(timeoutSeconds);
    auto lastLog = started;
    while (std::chrono::steady_clock::now() < deadline) {
        static_cast<void>(planet.pollBackgroundState());
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            std::fprintf(stderr, "[foundation-audit] Planet run failed: %s\n", status.error.c_str());
            return false;
        }
        const auto now = std::chrono::steady_clock::now();
        if (now - lastLog >= std::chrono::seconds(15)) {
            lastLog = now;
            const std::uint64_t step = status.snapshot ? status.snapshot->sample->time.step : 0U;
            std::printf("[foundation-audit] evolving step=%llu/%llu elapsed=%.1fs\n",
                        static_cast<unsigned long long>(step), static_cast<unsigned long long>(status.targetStep),
                        std::chrono::duration<double>(now - started).count());
            std::fflush(stdout);
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(15));
    }
    return false;
}

void saveFoundationPng(const PresentedFrame::Surface& surface, const std::filesystem::path& directory,
                       const std::string& filename) {
    if (surface && !directory.empty()) {
        std::filesystem::create_directories(directory);
        static_cast<void>(SDL_SavePNG(surface.get(), (directory / filename).string().c_str()));
    }
}

[[nodiscard]] PresentedFrame::Surface renderConvergedOrbital(render::device::GraphicsDevice& graphicsDevice,
                                                             ui::DiagnosticHud& desktop, PresentedFrame& frame,
                                                             DesktopScene& scene) {
    for (int frameIndex = 0; frameIndex < 64; ++frameIndex) {
        if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
            return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
        }
        if (!scene.globeBuffers.hasPendingGlobeTiles()) {
            break;
        }
        scene.globeBuffers.waitForPendingGlobeTiles();
    }
    return frame.download();
}

[[nodiscard]] bool captureSurfaceViewsForEpoch(render::device::GraphicsDevice& graphicsDevice,
                                               ui::DiagnosticHud& desktop, PresentedFrame& frame, DesktopScene& scene,
                                               const FoundationEpochMetrics& metrics,
                                               const std::filesystem::path& epochDirectory, std::FILE* reportFile,
                                               const char* epochLabel) {
    bool passed = true;
    for (const auto& site : metrics.contourSites) {
        if (!site.found) {
            continue;
        }
        const core::Vector3Double direction{site.directionUnit.x, site.directionUnit.y, site.directionUnit.z};
        const auto capturePose = [&](double altitudeMeters, double pitchRadians, const std::string& suffix,
                                     bool timeFrames) {
            if (!scene.planet.enterLocalSurface(direction, true, altitudeMeters, 0.35, pitchRadians).has_value()) {
                passed = false;
                return;
            }
            static_cast<void>(scene.planet.setSurfaceWaterRenderingVisible(false));
            for (int warmup = 0; warmup < 40; ++warmup) {
                if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                    passed = false;
                    return;
                }
            }
            saveFoundationPng(frame.download(), epochDirectory,
                              std::string("surface_") + site.identifier + "_" + suffix + ".png");
            if (!timeFrames) {
                return;
            }
            std::vector<double> frameMilliseconds(20U, 0.0);
            for (double& sampleMilliseconds : frameMilliseconds) {
                const auto start = std::chrono::steady_clock::now();
                if (drawDesktop(graphicsDevice, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                    passed = false;
                    return;
                }
                sampleMilliseconds =
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
            }
            std::ranges::sort(frameMilliseconds);
            const double medianMilliseconds = frameMilliseconds[frameMilliseconds.size() / 2U];
            const double framesPerSecond = medianMilliseconds > 0.0 ? (1000.0 / medianMilliseconds) : 0.0;
            for (std::FILE* target : {stdout, reportFile}) {
                if (target != nullptr) {
                    std::fprintf(target, "[foundation-audit] [%s] 3D %-18s %-10s median=%.2f ms (%.1f FPS)\n",
                                 epochLabel, site.identifier, suffix.c_str(), medianMilliseconds, framesPerSecond);
                }
            }
        };
        capturePose(80.0, -0.25, "alt80_dry", true);
        capturePose(350.0, -0.32, "alt350_dry", false);
    }
    static_cast<void>(scene.planet.leaveLocalSurface());
    return passed;
}

[[nodiscard]] bool captureEpochDiagnostics(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                                           PresentedFrame& frame, DesktopScene& scene,
                                           const std::filesystem::path& outputDirectory, std::FILE* reportFile,
                                           const char* epochLabel, double evolveSeconds, bool captureSurfaceViews) {
    const auto preparedOrbital = scene.planet.prepare(false);
    const auto snapshot = scene.planet.read().snapshot;
    const auto relief = snapshot ? engine::surfaceExplorer::prepareSurfaceRelief(*snapshot) : nullptr;
    if (!preparedOrbital || !snapshot || !relief || !relief->planetaryCells) {
        return false;
    }
    const auto sunVector = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
    const FoundationEpochMetrics metrics = measureFoundationEpochMetrics(*snapshot, *relief->planetaryCells, sunUnit);
    printFoundationEpochMetrics(stdout, epochLabel, evolveSeconds, metrics);
    if (reportFile != nullptr) {
        printFoundationEpochMetrics(reportFile, epochLabel, evolveSeconds, metrics);
    }
    const std::filesystem::path epochDirectory = outputDirectory / epochLabel;
    bool passed = true;

    const auto captureLayer = [&](bool flatMap, engine::planetView::Layer layer, bool showContours,
                                  const std::string& filename, double zoomValue = 1.0, double latitudeDegrees = 0.0,
                                  double longitudeDegrees = 0.0) {
        auto view = scene.planet.view();
        view.daylight = false;
        view.showGrid = false;
        view.vectorOverlay = engine::camera::VectorOverlayMode::None;
        view.flatMap = flatMap;
        view.layer = layer;
        view.showContours = showContours;
        view.flatCenterLatitudeRadians = latitudeDegrees * (std::numbers::pi / 180.0);
        view.flatCenterLongitudeRadians = longitudeDegrees * (std::numbers::pi / 180.0);
        (flatMap ? view.flatZoom : view.zoom) = zoomValue;
        passed &= scene.planet.applyView(view).has_value();
        const auto surface = renderConvergedOrbital(graphicsDevice, desktop, frame, scene);
        passed &= (surface != nullptr);
        saveFoundationPng(surface, epochDirectory, filename);
    };

    using Layer = engine::planetView::Layer;
    captureLayer(false, Layer::natural, false, "globe_natural.png");
    captureLayer(false, Layer::elevation, true, "globe_elevation.png");
    captureLayer(true, Layer::natural, false, "flat_natural.png");
    captureLayer(true, Layer::elevation, true, "flat_elevation.png");
    captureLayer(true, Layer::temperature, false, "flat_temperature.png");
    captureLayer(true, Layer::precipitation, false, "flat_precipitation.png");
    captureLayer(true, Layer::volcanicEdifices, false, "flat_volcanic_edifices.png");
    for (const auto& site : metrics.contourSites) {
        if (site.found) {
            captureLayer(true, Layer::natural, true, std::string("contour_zoom16_") + site.identifier + ".png", 16.0,
                         site.latitudeDegrees, site.longitudeDegrees);
            captureLayer(true, Layer::natural, true, std::string("contour_zoom48_") + site.identifier + ".png", 48.0,
                         site.latitudeDegrees, site.longitudeDegrees);
        }
    }
    return captureSurfaceViews ? (passed && captureSurfaceViewsForEpoch(graphicsDevice, desktop, frame, scene, metrics,
                                                                        epochDirectory, reportFile, epochLabel))
                               : passed;
}

} // namespace

bool runTerrainFoundationAuditGpu(render::device::GraphicsDevice& graphicsDevice) {
    const auto readEnvironment = [](const char* name) -> std::string_view {
        const char* value = std::getenv(name);
        return value != nullptr ? std::string_view(value) : std::string_view{};
    };
    const std::string_view outputEnvironment = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_DIR");
    const std::filesystem::path outputDirectory = !outputEnvironment.empty()
                                                      ? std::filesystem::path(outputEnvironment)
                                                      : std::filesystem::path(".out/foundation-audit");
    std::filesystem::create_directories(outputDirectory);
    const std::string_view levelEnvironment = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_LEVEL");
    const unsigned subdivisionLevel =
        (!levelEnvironment.empty() && levelEnvironment[0] >= '3' && levelEnvironment[0] <= '6')
            ? static_cast<unsigned>(levelEnvironment[0] - '0')
            : 6U;
    const std::string_view stepsEnvironment = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_STEPS");
    const std::uint64_t totalSteps =
        !stepsEnvironment.empty() ? std::max<std::uint64_t>(10U, std::strtoull(stepsEnvironment.data(), nullptr, 10))
                                  : 914U;
    const bool captureSurfaceViews = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_SKIP_3D") != "1";

    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);
    static_cast<void>(scene.planet.setFastGenerationMode(true));
    PresentedFrame frame;
    std::FILE* reportFile = std::fopen((outputDirectory / "metrics.txt").string().c_str(), "w");
    const std::uint64_t step500Myr = std::clamp<std::uint64_t>((totalSteps * 500U + 2284U) / 4568U, 1U, totalSteps);
    engine::planetRun::Configuration configuration{
        .seed = 42U, .surfaceRefinements = subdivisionLevel, .stepCount = totalSteps, .targetStep = step500Myr};

    const auto startTime = std::chrono::steady_clock::now();
    bool passed = scene.planet.start(configuration).has_value() && waitFoundationPlanetPaused(scene.planet, 1800);
    if (passed) {
        const double elapsed500Seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - startTime).count();
        passed = captureEpochDiagnostics(graphicsDevice, desktop, frame, scene, outputDirectory, reportFile, "500Myr",
                                         elapsed500Seconds, captureSurfaceViews);
        if (passed && step500Myr < totalSteps) {
            const auto resumeTime = std::chrono::steady_clock::now();
            passed = scene.planet.runTo(totalSteps).has_value() && waitFoundationPlanetPaused(scene.planet, 2400);
            if (passed) {
                const double elapsedFullSeconds =
                    elapsed500Seconds +
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - resumeTime).count();
                passed = captureEpochDiagnostics(graphicsDevice, desktop, frame, scene, outputDirectory, reportFile,
                                                 "4568Myr", elapsedFullSeconds, captureSurfaceViews);
            }
        }
    }
    if (reportFile != nullptr) {
        std::fclose(reportFile);
    }
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
