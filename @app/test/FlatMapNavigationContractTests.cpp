#include "FlatMapNavigationContractTests.hpp"
#include "OrbitalFrameCapture.hpp"

#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {

namespace {

struct Viewport {
    int width;
    int height;
    float panLimitDegrees;
    float zoomedOutLimitDegrees;
};

constexpr Viewport square{512, 512, 65.54348f, 62.60870f};
constexpr Viewport wide{1024, 512, 76.60714f, 75.0f};
constexpr float polarZoom = 8.0f;
constexpr float latitudeToleranceDegrees = 0.0001f;
constexpr float degreesPerRadian = 180.0f / std::numbers::pi_v<float>;

std::array<int, 2> countBlankEdgeRows(
    const std::vector<std::uint8_t>& image,
    const std::array<std::uint8_t, 3>& background,
    const Viewport& viewport
) {
    // At the center meridian the only clear rows are beyond a pole.
    const auto isBlank = [&](int row) {
        const auto offset = (static_cast<std::size_t>(row) * viewport.width + viewport.width / 2) * 4U;
        return std::equal(background.begin(), background.end(), image.data() + offset);
    };
    int top = 0;
    while (top < viewport.height && isBlank(top)) {
        ++top;
    }
    int bottom = 0;
    while (bottom < viewport.height && isBlank(viewport.height - 1 - bottom)) {
        ++bottom;
    }
    return {top, bottom};
}

} // namespace

bool verifyFlatMapNavigation(
    const render::device::GraphicsDevice& graphicsDevice,
    const render::simulation::GpuSimulationEngine& simulation,
    const render::world::WorldRenderer& renderer,
    engine::world::SimulationWorldState& world
) {
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> squareWindow(
        SDL_CreateWindow("DeRivean flat map square fixture", square.width, square.height, SDL_WINDOW_HIDDEN),
        SDL_DestroyWindow
    );
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> wideWindow(
        SDL_CreateWindow("DeRivean flat map wide fixture", wide.width, wide.height, SDL_WINDOW_HIDDEN),
        SDL_DestroyWindow
    );
    const OrbitalFrameCapture squareFrame(graphicsDevice, square.width, square.height);
    const OrbitalFrameCapture wideFrame(graphicsDevice, wide.width, wide.height);
    if (!squareWindow || !wideWindow || !squareFrame.isReady() || !wideFrame.isReady()) {
        std::fprintf(stderr, "[test-gpu] #308 fixture setup failed: %s\n", SDL_GetError());
        return false;
    }

    // The production router can process navigation without initialized HUD or swapchain resources.
    ui::DiagnosticHud inputHud;
    input::DesktopInputState desktopInput{};
    // Simulate width rounding when logical coordinates and backing pixels have different aspect ratios.
    const auto makeInputViewport = [](const Viewport& viewport) {
        return input::DesktopViewport{
            viewport.width - 1, viewport.height,
            static_cast<std::uint32_t>(viewport.width), static_cast<std::uint32_t>(viewport.height),
        };
    };
    auto squareInputViewport = makeInputViewport(square);
    auto wideInputViewport = makeInputViewport(wide);
    const auto sendEvent = [&](SDL_Event event, SDL_Window* window, const Viewport& viewport) {
        auto& inputViewport = window == squareWindow.get() ? squareInputViewport : wideInputViewport;
        if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED) {
            event.window.windowID = SDL_GetWindowID(window);
            event.window.data1 = viewport.width;
            event.window.data2 = viewport.height;
        }
        input::handleDesktopEvent(event, window, inputHud, world, desktopInput, inputViewport, 0.0);
    };
    auto& camera = world.cameraState;
    camera.orbitalDiagnosticOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
    camera.orbitalFlatCenterLonRadians = 0.0f;
    std::vector<std::uint8_t> image;
    const auto capture = [&](const OrbitalFrameCapture& frame) {
        return frame.capture(renderer, simulation, world, {0.0f, 1.0f, 0.0f}, 1.0f, image);
    };

    bool passed = true;
    SDL_Event press{};
    press.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    press.button.button = SDL_BUTTON_LEFT;
    SDL_Event drag{};
    drag.type = SDL_EVENT_MOUSE_MOTION;
    SDL_Event wheel{};
    wheel.type = SDL_EVENT_MOUSE_WHEEL;
    wheel.wheel.y = -1.0f;
    SDL_Event resize{};
    resize.type = SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED;

    for (const auto& viewport : {square, wide}) {
        const bool squareViewport = viewport.width == square.width;
        const auto& frame = squareViewport ? squareFrame : wideFrame;
        auto* window = squareViewport ? squareWindow.get() : wideWindow.get();

        camera.orbitalFlatZoom = 1.0f;
        camera.orbitalFlatCenterLatRadians = 0.0f;
        sendEvent(press, window, viewport);
        drag.motion.yrel = static_cast<float>(viewport.height) * 3.0f;
        sendEvent(drag, window, viewport);
        if (!capture(frame)) {
            return false;
        }
        const std::array<std::uint8_t, 3> background{image[0], image[1], image[2]};
        const auto overviewRows = countBlankEdgeRows(image, background, viewport);
        passed &= camera.orbitalFlatCenterLatRadians == 0.0f &&
            overviewRows[0] > 0 && overviewRows[0] == overviewRows[1] && 2 * overviewRows[0] < viewport.height;

        for (const float pole : {1.0f, -1.0f}) {
            camera.orbitalFlatZoom = polarZoom;
            camera.orbitalFlatCenterLatRadians = 0.0f;
            drag.motion.yrel = pole * static_cast<float>(viewport.height) * 3.0f;
            sendEvent(drag, window, viewport);
            if (!capture(frame)) {
                return false;
            }
            const auto dragRows = countBlankEdgeRows(image, background, viewport);
            const float dragLatitudeDegrees = camera.orbitalFlatCenterLatRadians * degreesPerRadian;

            sendEvent(wheel, window, viewport);
            if (!capture(frame)) {
                return false;
            }
            const auto zoomRows = countBlankEdgeRows(image, background, viewport);
            const float zoomLatitudeDegrees = camera.orbitalFlatCenterLatRadians * degreesPerRadian;
            const bool inputMatches = std::abs(dragLatitudeDegrees - pole * viewport.panLimitDegrees) <=
                    latitudeToleranceDegrees &&
                std::abs(zoomLatitudeDegrees - pole * viewport.zoomedOutLimitDegrees) <= latitudeToleranceDegrees;
            const bool rowsMatch = dragRows == std::array{0, 0} && zoomRows == std::array{0, 0};
            std::printf(
                "[test-gpu] #308 %dx%d pole=%+.0f drag=%.5f blank=%d/%d zoom=%.5f blank=%d/%d overview=%d/%d (%s)\n",
                viewport.width, viewport.height, pole, dragLatitudeDegrees, dragRows[0], dragRows[1],
                zoomLatitudeDegrees, zoomRows[0], zoomRows[1], overviewRows[0], overviewRows[1],
                inputMatches && rowsMatch ? "PASS" : "FAIL"
            );
            passed &= inputMatches && rowsMatch;

            if (!squareViewport) {
                camera.orbitalFlatZoom = polarZoom;
                camera.orbitalFlatCenterLatRadians = viewport.panLimitDegrees * pole / degreesPerRadian;
                sendEvent(resize, squareWindow.get(), square);
                if (!capture(squareFrame)) {
                    return false;
                }
                const auto resizedRows = countBlankEdgeRows(image, background, square);
                const float resizedLatitudeDegrees = camera.orbitalFlatCenterLatRadians * degreesPerRadian;
                sendEvent(resize, wideWindow.get(), wide);
                const bool resizeMatches = std::abs(resizedLatitudeDegrees - pole * square.panLimitDegrees) <=
                        latitudeToleranceDegrees &&
                    resizedRows == std::array{0, 0} &&
                    camera.orbitalFlatCenterLatRadians * degreesPerRadian == resizedLatitudeDegrees;
                std::printf("[test-gpu] #308 wide to square pole=%+.0f latitude=%.5f blank=%d/%d (%s)\n",
                            pole, resizedLatitudeDegrees, resizedRows[0], resizedRows[1], resizeMatches ? "PASS" : "FAIL");
                passed &= resizeMatches;
            }
        }
    }
    return passed;
}

} // namespace derivean::application::test
