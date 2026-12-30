#include "GpuContractTests.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/schema/SurfaceFlashlightMode.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <optional>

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
        // Evaluate matte sunlit vs dark-side vs flashlight illumination on cooled post-condensation solid crust
        // (10 Myr); Year-0 starts as a globally molten magma ocean and 1 Myr still sits beneath 171 bar supercritical
        // steam immediately after the ~634 kyr magma-ocean lock-up (Lebrun et al. 2013).
        configuration.targetStep = 10U;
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

        // 1. Land on sunlit surface with daylight ON by default and verify matte sunlit vs dark-side contrast.
        passed = scene.planet.view().daylight;
        const auto preparedOrbital = scene.planet.prepare();
        std::optional<core::Vector3Double> sunlitSite{};
        std::optional<core::Vector3Double> nightSite{};
        if (preparedOrbital) {
            const auto sunDirection = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            sunlitSite = core::Vector3Double{sunDirection.x, sunDirection.y, sunDirection.z};
            nightSite = core::Vector3Double{-sunDirection.x, -sunDirection.y, -sunDirection.z};
        }
        passed &= scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value();
        if (const auto preparedLanded = scene.planet.prepare(false);
            preparedLanded && (*preparedLanded)->status.snapshot && (*preparedLanded)->status.snapshot->columns()) {
            const double expectedPressureScale =
                (*preparedLanded)->status.snapshot->columns()->atmosphere.surfacePressurePascals /
                simulation::columnAtmosphere::standardAtmospherePascals;
            passed &= expectedPressureScale > 0.0 &&
                      std::abs((*preparedLanded)->surfaceAtmosphericRendering.surfaceAtmosphericPressureScale -
                               expectedPressureScale) < 1.0e-9;
        } else {
            passed = false;
        }
        const auto renderStart = std::chrono::steady_clock::now();
        const auto landed = renderFrame("surface-landing");
        const double landedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - renderStart).count();
        // Toggling orbital/flat-map daylight OFF must preserve full 3D sunlight and atmospheric sky.
        passed &= scene.planet.setDaylight(false).has_value();
        const auto landedWithFlatMapDaylight = renderFrame("surface-landing-flat-map-daylight");
        passed &= !scene.planet.view().daylight;
        passed &= scene.planet.setDaylight(true).has_value();
        // Landing on the antisolar night hemisphere must darken the surface relative to the sunlit hemisphere.
        passed &= scene.planet.enterLocalSurface(nightSite, true, 120.0, 0.45, -0.20).has_value();
        const auto landedNightSide = renderFrame("surface-landing-night-side");
        passed &= scene.planet.enterLocalSurface(sunlitSite, true, 120.0, 0.45, -0.20).has_value();
        if (landed != nullptr && landedWithFlatMapDaylight != nullptr && landedNightSide != nullptr) {
            const double groundLuminance = sampleMeanLuminance(*landed, 160, 210, 320, 120);
            const double skyLuminance = sampleMeanLuminance(*landed, 160, 20, 320, 80);
            const double flatMapDaylightGroundLuminance =
                sampleMeanLuminance(*landedWithFlatMapDaylight, 160, 210, 320, 120);
            const double flatMapDaylightSkyLuminance =
                sampleMeanLuminance(*landedWithFlatMapDaylight, 160, 20, 320, 80);
            const double nightGroundLuminance = sampleMeanLuminance(*landedNightSide, 160, 210, 320, 120);
            const std::size_t visibleChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] landed %.1fms groundLum=%.2f skyLum=%.2f mapFlatOffGround=%.2f "
                        "mapFlatOffSky=%.2f nightGroundLum=%.2f visibleChunks=%zu heightfields=%u\n",
                        landedMilliseconds, groundLuminance, skyLuminance, flatMapDaylightGroundLuminance,
                        flatMapDaylightSkyLuminance, nightGroundLuminance, visibleChunks,
                        scene.planet.surfaceHeightfieldChunkCount());
            passed &= (visibleChunks > 20U) && (groundLuminance > 15.0) && (skyLuminance > 15.0) &&
                      (flatMapDaylightGroundLuminance > 15.0) && (flatMapDaylightSkyLuminance > 15.0) &&
                      (std::abs(flatMapDaylightGroundLuminance - groundLuminance) < 2.0) &&
                      (std::abs(flatMapDaylightSkyLuminance - skyLuminance) < 2.0) &&
                      (groundLuminance > nightGroundLuminance + 8.0);
        } else {
            passed = false;
        }

        // 2. Climb above 500 m AGL while flying laterally at bounded 120 m/s cruise.
        passed &= scene.planet.setSurfaceOrientation(0.45, 0.0).has_value();
        engine::surfaceExplorer::SurfaceMotion flight{};
        flight.forward = 1.0;
        flight.vertical = 1.0;
        flight.accelerated = true;
        passed &= scene.planet.setSurfaceCruiseSpeed(120.0).has_value();
        const auto flightStart = std::chrono::steady_clock::now();
        passed &= scene.planet.stepSurfaceMotion(flight, 6.0).has_value();
        const double flightMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - flightStart).count();
        passed &= scene.planet.setSurfaceOrientation(0.45, -0.18).has_value();
        const auto farRenderStart = std::chrono::steady_clock::now();
        const auto farFlight = renderFrame("surface-far-flight");
        const double farRenderMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - farRenderStart).count();
        if (farFlight != nullptr) {
            const double farGroundLuminance = sampleMeanLuminance(*farFlight, 160, 210, 320, 120);
            const std::size_t farChunks = scene.planet.surfaceVisibleChunkCount();
            std::printf("[planet-surface-test] farFlight step=%.1fms render=%.1fms alt=%.1fm groundLum=%.2f "
                        "visibleChunks=%zu\n",
                        flightMilliseconds, farRenderMilliseconds, scene.planet.surfaceState().explorer.altitudeMeters,
                        farGroundLuminance, farChunks);
            passed &= (scene.planet.surfaceState().explorer.altitudeMeters > 500.0) && (farChunks > 20U) &&
                      (farGroundLuminance > 10.0);
        } else {
            passed = false;
        }

        // 3. Verify flashlight illuminates dark matte terrain (Off vs Searchlight).
        const auto snapshot = scene.planet.read().snapshot;
        const auto& grid = *snapshot->surfaceGrid();
        core::Vector3Double darkSite = grid.cellDirections.front();
        double lowestTemperature = 1.0e9;
        for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
            const double temperature = snapshot->surfaceSkinTemperatureKelvin(column);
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
