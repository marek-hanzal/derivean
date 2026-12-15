#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

double sampleMeanLuminance(const SDL_Surface& surface, int startX, int startY, int width, int height) {
    double sum = 0.0;
    std::size_t count = 0U;
    for (int row = startY; row < startY + height && row < surface.h; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = startX; column < startX + width && column < surface.w; ++column) {
            const double red = pixels[column * 3 + 0];
            const double green = pixels[column * 3 + 1];
            const double blue = pixels[column * 3 + 2];
            sum += 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            ++count;
        }
    }
    return count > 0U ? (sum / static_cast<double>(count)) : 0.0;
}

// Verify parallel WorkQueue chunk batching produces bit-for-bit identical GPU draw buffers to sequential execution.
bool verifyWorkQueueBatchDeterminism(const PlanetControl& planet) {
    const auto status = planet.read();
    if (!status.snapshot || !planet.surfaceActive()) {
        return false;
    }
    const auto& surface = planet.surfaceState();
    const double radiusMeters = status.snapshot->reference.meanSurfaceRadiusMeters;
    const auto view =
        engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, radiusMeters, surface.relief.get());
    std::vector<glm::vec4> visible;
    render::world::selectVisibleSurfaceChunks(surface.chunkStream, view, radiusMeters, 0.6, 1.6, visible,
                                              surface.relief.get(), &surface.explorer);
    if (visible.empty()) {
        std::fprintf(stderr, "[planet-surface-test] Expected visible chunks for WorkQueue determinism check.\n");
        return false;
    }

    render::world::RegionalSurfaceGeometry sequentialGeometry{};
    render::world::PlanetSurfaceUniforms sequentialUniforms{};
    render::world::buildRegionalSurfaceGeometry(sequentialGeometry, sequentialUniforms, visible, surface.explorer,
                                                radiusMeters, surface.relief.get(), nullptr, nullptr);

    core::WorkQueue queue(4U);
    std::vector<render::world::RegionalSurfaceGeometry> scratch;
    render::world::RegionalSurfaceGeometry parallelGeometry{};
    render::world::PlanetSurfaceUniforms parallelUniforms{};
    render::world::buildRegionalSurfaceGeometry(parallelGeometry, parallelUniforms, visible, surface.explorer,
                                                radiusMeters, surface.relief.get(), &queue, &scratch);

    const bool identical = sequentialGeometry.drawWords == parallelGeometry.drawWords &&
                           sequentialGeometry.chunkCount == parallelGeometry.chunkCount &&
                           sequentialGeometry.transitionChunkCount == parallelGeometry.transitionChunkCount &&
                           sequentialGeometry.mixedChunkCount == parallelGeometry.mixedChunkCount &&
                           sequentialGeometry.wallCount == parallelGeometry.wallCount &&
                           sequentialGeometry.gapCount == parallelGeometry.gapCount;
    if (!identical) {
        std::fprintf(stderr, "[planet-surface-test] WorkQueue parallel chunk geometry diverged from sequential.\n");
    }
    return identical;
}

} // namespace

bool verifyPlanetSurface(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[planet-surface-test] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(headless, 640, 360, 1.0f, false, false)) {
            headless.shutdown();
            return false;
        }

        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 2U;
        configuration.stepCount = 4568U;
        // Evaluate matte sunlit vs dark-side vs flashlight illumination on cooled solid crust (1 Myr);
        // Year-0 starts as a globally molten 2,040 K magma ocean whose blackbody incandescence dominates daylight.
        configuration.targetStep = 1U;
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            return false;
        }

        PresentedFrame frame;
        const auto renderFrame = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[planet-surface-test] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Land on sunlit surface with daylight ON by default and verify matte terrain + WorkQueue determinism.
        passed = scene.planet.view().daylight;
        const auto preparedOrbital = scene.planet.prepare();
        std::optional<core::Vector3Double> sunlitSite{};
        if (preparedOrbital) {
            const auto sunDirection = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            sunlitSite = core::Vector3Double{sunDirection.x, sunDirection.y, sunDirection.z};
        }
        passed &= scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value();
        passed &= verifyWorkQueueBatchDeterminism(scene.planet);
        const auto renderStart = std::chrono::steady_clock::now();
        const auto landed = renderFrame("surface-landing");
        const double landedMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - renderStart).count();
        passed &= scene.planet.setDaylight(false).has_value();
        const auto landedNoDaylight = renderFrame("surface-landing-no-daylight");
        passed &= scene.planet.setDaylight(true).has_value();
        if (landed != nullptr && landedNoDaylight != nullptr) {
            const double groundLuminance = sampleMeanLuminance(*landed, 160, 210, 320, 120);
            const double groundNoDaylightLuminance = sampleMeanLuminance(*landedNoDaylight, 160, 210, 320, 120);
            const std::size_t visibleChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] landed %.1fms groundLum=%.2f noDaylightLum=%.2f visibleChunks=%zu "
                        "mixed=%u walls=%u\n",
                        landedMs, groundLuminance, groundNoDaylightLuminance, visibleChunks,
                        scene.planet.surfaceMixedChunkCount(), scene.planet.surfaceWallCount());
            passed &= (visibleChunks > 20U) && (groundLuminance > 15.0) &&
                      (groundLuminance > groundNoDaylightLuminance + 8.0);
        } else {
            passed = false;
        }

        // 2. Fly >30 km laterally at elevated level flight (triggering multiple chart switches & chunk loads).
        passed &= scene.planet.setSurfaceOrientation(0.45, 0.0).has_value();
        engine::surfaceExplorer::SurfaceMotion flight{};
        flight.forward = 1.0;
        flight.vertical = 0.5;
        flight.accelerated = true;
        passed &= scene.planet.setSurfaceCruiseSpeed(800.0).has_value();
        const auto flightStart = std::chrono::steady_clock::now();
        passed &= scene.planet.stepSurfaceMotion(flight, 6.0).has_value();
        const double flightMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flightStart).count();
        passed &= scene.planet.setSurfaceOrientation(0.45, -0.18).has_value();
        const auto farRenderStart = std::chrono::steady_clock::now();
        const auto farFlight = renderFrame("surface-far-flight");
        const double farRenderMs =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - farRenderStart).count();
        if (farFlight != nullptr) {
            const double farGroundLuminance = sampleMeanLuminance(*farFlight, 160, 210, 320, 120);
            const std::size_t farChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] farFlight step=%.1fms render=%.1fms alt=%.1fm groundLum=%.2f "
                        "visibleChunks=%zu\n",
                        flightMs, farRenderMs, scene.planet.surfaceState().explorer.altitudeMeters, farGroundLuminance,
                        farChunks);
            passed &= (scene.planet.surfaceState().explorer.altitudeMeters > 500.0) && (farChunks > 20U) &&
                      (farGroundLuminance > 10.0);
        } else {
            passed = false;
        }

        // 3. Verify flashlight illuminates dark matte terrain (Off vs Searchlight).
        const auto snapshot = scene.planet.read().snapshot;
        const auto& grid = *snapshot->sample->matter->grid;
        const auto& fields = *snapshot->sample->matter->fields;
        core::Vector3Double darkSite = grid.cellDirections.front();
        double lowestTemperature = 1.0e9;
        for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
            const double temperature =
                snapshot->material[world::surfaceCellIndex(column, fields.radialLayerCount)].temperatureKelvin;
            if (temperature < lowestTemperature) {
                lowestTemperature = temperature;
                darkSite = grid.cellDirections[column];
            }
        }
        passed &= scene.planet.enterLocalSurface(darkSite, false, 0.0, 0.0, -0.35).has_value();
        passed &= scene.planet.setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode::Off).has_value();
        const auto darkOff = renderFrame("flashlight-off");
        passed &= scene.planet.setSurfaceFlashlightMode(render::world::SurfaceFlashlightMode::Searchlight).has_value();
        const auto darkOn = renderFrame("flashlight-searchlight");
        if (darkOff != nullptr && darkOn != nullptr) {
            const double flashlightOffLuminance = sampleMeanLuminance(*darkOff, 220, 200, 200, 120);
            const double flashlightSearchlightLuminance = sampleMeanLuminance(*darkOn, 220, 200, 200, 120);
            std::printf("[planet-surface-test] flashlight offLum=%.2f searchlightLum=%.2f\n", flashlightOffLuminance,
                        flashlightSearchlightLuminance);
            passed &= (flashlightSearchlightLuminance > flashlightOffLuminance + 10.0);
        } else {
            passed = false;
        }

        // 4. Toggle 2:1 surface flat map (with player marker) and return cleanly to orbit.
        passed &= scene.planet.setSurfaceFlatMap(true).has_value();
        const auto surfaceMap = renderFrame("surface-flat-map");
        passed &= (surfaceMap != nullptr);
        passed &= scene.planet.leaveLocalSurface().has_value() && !scene.planet.surfaceActive();
        const auto backToOrbit = renderFrame("return-orbit");
        passed &= (backToOrbit != nullptr);

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
