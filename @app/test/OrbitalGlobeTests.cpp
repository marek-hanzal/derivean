#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <chrono>
#include <cstdio>
#include <thread>

namespace derivean::application::test {
namespace {

bool waitPlanetReady(PlanetControl& planet) {
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(15);
    while (std::chrono::steady_clock::now() < deadline) {
        const auto status = planet.read();
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            return true;
        }
        if (status.phase == engine::planetRun::Phase::failed) {
            std::fprintf(stderr, "[orbital-globe-test] Planet initialization failed: %s\n", status.error.c_str());
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    std::fprintf(stderr, "[orbital-globe-test] Timed out waiting for planet initialization.\n");
    return false;
}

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

bool verifyOrbitalGlobe(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[orbital-globe-test] Headless GPU init failed.\n");
        return false;
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(headless, 640, 360, 1.0f, false, false)) {
            std::fprintf(stderr, "[orbital-globe-test] HUD init failed.\n");
            headless.shutdown();
            return false;
        }

        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 2U;
        configuration.stepCount = 4568U;
        configuration.targetStep = 0U;
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            return false;
        }

        PresentedFrame frame;
        const auto renderAndCheck = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[orbital-globe-test] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Natural orbital globe with matte reflectance + Planck blackbody emission under AgX
        const auto naturalSurface = renderAndCheck("natural-globe");
        passed = naturalSurface != nullptr;
        if (passed) {
            const double centerLuminance = sampleMeanLuminance(*naturalSurface, 280, 140, 80, 80);
            const double spaceLuminance = sampleMeanLuminance(*naturalSurface, 20, 60, 60, 60);
            std::printf("[orbital-globe-test] natural globe centerLum=%.2f spaceLum=%.2f\n", centerLuminance,
                        spaceLuminance);
            passed &= (centerLuminance > 25.0) && (centerLuminance > spaceLuminance * 2.0);
        }

        // 2. 2:1 flat map with Voronoi grid enabled
        auto view = scene.planet.view();
        view.flatMap = true;
        view.showGrid = true;
        passed &= scene.planet.applyView(view).has_value();
        const auto flatSurface = renderAndCheck("flat-map-grid");
        if (flatSurface != nullptr) {
            const double mapLuminance = sampleMeanLuminance(*flatSurface, 200, 100, 240, 160);
            std::printf("[orbital-globe-test] flat map grid meanLum=%.2f\n", mapLuminance);
            passed &= (mapLuminance > 20.0);
        } else {
            passed = false;
        }

        // 3. Temperature diagnostic layer on orbital globe
        view.flatMap = false;
        view.showGrid = false;
        view.layer = engine::planetView::Layer::temperature;
        passed &= scene.planet.applyView(view).has_value();
        const auto temperatureSurface = renderAndCheck("temperature-layer");
        if (temperatureSurface != nullptr) {
            const double temperatureLuminance = sampleMeanLuminance(*temperatureSurface, 280, 140, 80, 80);
            std::printf("[orbital-globe-test] temperature layer centerLum=%.2f\n", temperatureLuminance);
            passed &= (temperatureLuminance > 30.0);
        } else {
            passed = false;
        }

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
