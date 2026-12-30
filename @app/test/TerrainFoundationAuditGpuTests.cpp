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
#include <array>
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

namespace derivean::application::test {
namespace {

[[nodiscard]] bool waitFoundationPlanetPaused(PlanetControl& planet, int timeoutSeconds) {
    const auto started = std::chrono::steady_clock::now();
    auto lastLogTime = started;
    while (std::chrono::steady_clock::now() - started < std::chrono::seconds(timeoutSeconds)) {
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
        if (now - lastLogTime >= std::chrono::seconds(15)) {
            lastLogTime = now;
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

void saveFoundationPng(const PresentedFrame::Surface& surface, const std::filesystem::path& filePath) {
    if (surface) {
        static_cast<void>(SDL_SavePNG(surface.get(), filePath.string().c_str()));
    }
}

[[nodiscard]] bool captureSurfaceViewsForEpoch(render::device::GraphicsDevice& graphicsDevice,
                                               ui::DiagnosticHud& desktop, PresentedFrame& frame, DesktopScene& scene,
                                               const FoundationEpochMetrics& metrics,
                                               const std::filesystem::path& epochDirectory, std::FILE* reportFile,
                                               const char* epochLabel) {
    bool passed = true;
    const auto drawFrame = [&]() {
        return drawDesktop(graphicsDevice, desktop, &frame, &scene) == DesktopFrameResult::Complete;
    };
    for (const auto& site : metrics.contourSites) {
        if (!site.found) {
            continue;
        }
        const core::Vector3Double direction{site.directionUnit.x, site.directionUnit.y, site.directionUnit.z};
        const auto capturePose = [&](double altitudeMeters, double pitchRadians, const char* suffix, bool timeFrames) {
            bool rendered =
                scene.planet.enterLocalSurface(direction, true, altitudeMeters, 0.35, pitchRadians).has_value();
            for (int warmupFrameIndex = 0; rendered && warmupFrameIndex < 40; ++warmupFrameIndex) {
                rendered = drawFrame();
            }
            if (!rendered) {
                passed = false;
                return;
            }
            saveFoundationPng(frame.download(),
                              epochDirectory / (std::string("surface_") + site.identifier + "_" + suffix + ".png"));
            if (!timeFrames) {
                return;
            }
            std::array<double, 20U> frameMilliseconds{};
            for (double& sampleMilliseconds : frameMilliseconds) {
                const auto start = std::chrono::steady_clock::now();
                rendered &= drawFrame();
                sampleMilliseconds =
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
            }
            passed &= rendered;
            std::ranges::sort(frameMilliseconds);
            const double medianMilliseconds = frameMilliseconds[frameMilliseconds.size() / 2U];
            const double framesPerSecond = medianMilliseconds > 0.0 ? (1000.0 / medianMilliseconds) : 0.0;
            for (std::FILE* target : {stdout, reportFile}) {
                if (target != nullptr) {
                    std::fprintf(target, "[foundation-audit] [%s] 3D %-18s %-10s median=%.2f ms (%.1f FPS)\n",
                                 epochLabel, site.identifier, suffix, medianMilliseconds, framesPerSecond);
                }
            }
        };
        capturePose(80.0, -0.25, "alt80_dry", true);
        capturePose(350.0, -0.32, "alt350_dry", false);
    }
    passed &= scene.planet.leaveLocalSurface().has_value();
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
    std::filesystem::create_directories(epochDirectory);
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
        for (int frameIndex = 0; frameIndex < 64 && passed; ++frameIndex) {
            passed &= drawDesktop(graphicsDevice, desktop, &frame, &scene) == DesktopFrameResult::Complete;
            if (!scene.globeBuffers.hasPendingGlobeTiles()) {
                break;
            }
            scene.globeBuffers.waitForPendingGlobeTiles();
        }
        const auto surface = frame.download();
        passed &= (surface != nullptr);
        saveFoundationPng(surface, epochDirectory / filename);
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
            for (const double zoomLevel : {16.0, 48.0}) {
                const std::string filename =
                    "contour_zoom" + std::to_string(static_cast<int>(zoomLevel)) + "_" + site.identifier + ".png";
                captureLayer(true, Layer::natural, true, filename, zoomLevel, site.latitudeDegrees,
                             site.longitudeDegrees);
            }
        }
    }
    return captureSurfaceViews ? (passed && captureSurfaceViewsForEpoch(graphicsDevice, desktop, frame, scene, metrics,
                                                                        epochDirectory, reportFile, epochLabel))
                               : passed;
}

} // namespace

bool runTerrainFoundationAuditGpu(render::device::GraphicsDevice& graphicsDevice) {
    const auto readEnvironment = [](const char* name) {
        const char* value = std::getenv(name);
        return value != nullptr ? std::string_view(value) : std::string_view{};
    };
    const std::string_view outputEnvironment = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_DIR");
    const std::filesystem::path outputDirectory{outputEnvironment.empty() ? ".out/foundation-audit"
                                                                          : outputEnvironment};
    std::filesystem::create_directories(outputDirectory);
    const std::string_view levelEnvironment = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_LEVEL");
    const unsigned subdivisionLevel =
        (!levelEnvironment.empty() && levelEnvironment[0] >= '3' && levelEnvironment[0] <= '6')
            ? static_cast<unsigned>(levelEnvironment[0] - '0')
            : 6U;
    const std::string stepsEnvironmentString(readEnvironment("DERIVEAN_FOUNDATION_AUDIT_STEPS"));
    const std::uint64_t totalSteps =
        stepsEnvironmentString.empty()
            ? 914U
            : std::max<std::uint64_t>(10U, std::strtoull(stepsEnvironmentString.c_str(), nullptr, 10));
    const bool captureSurfaceViews = readEnvironment("DERIVEAN_FOUNDATION_AUDIT_SKIP_3D") != "1";

    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphicsDevice, 1280, 720, 1.0f, false, false)) {
        return false;
    }
    DesktopScene scene;
    desktop.bindPlanet(scene.planet);
    if (!scene.planet.setFastGenerationMode(true)) {
        return false;
    }
    PresentedFrame frame;
    std::FILE* reportFile = std::fopen((outputDirectory / "metrics.txt").string().c_str(), "w");
    const std::uint64_t stepFiveHundredMillionYears =
        std::clamp<std::uint64_t>((totalSteps * 500U + 2284U) / 4568U, 1U, totalSteps);
    engine::planetRun::Configuration configuration{.seed = 42U,
                                                   .surfaceRefinements = subdivisionLevel,
                                                   .stepCount = totalSteps,
                                                   .targetStep = stepFiveHundredMillionYears};
    double cumulativeEvolveSeconds = 0.0;
    const auto runEpoch = [&](const char* epochLabel, std::uint64_t targetStep, int timeoutSeconds, bool initialRun) {
        const auto phaseStart = std::chrono::steady_clock::now();
        const bool evolved =
            (initialRun ? scene.planet.start(configuration) : scene.planet.runTo(targetStep)).has_value() &&
            waitFoundationPlanetPaused(scene.planet, timeoutSeconds);
        cumulativeEvolveSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - phaseStart).count();
        return evolved && captureEpochDiagnostics(graphicsDevice, desktop, frame, scene, outputDirectory, reportFile,
                                                  epochLabel, cumulativeEvolveSeconds,
                                                  captureSurfaceViews && scene.planet.isSurfaceLandingUnlocked());
    };
    bool passed = runEpoch("500Myr", stepFiveHundredMillionYears, 1800, true);
    if (passed && stepFiveHundredMillionYears < totalSteps) {
        passed = runEpoch("4568Myr", totalSteps, 3600, false);
    }
    if (reportFile != nullptr) {
        std::fclose(reportFile);
    }
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
