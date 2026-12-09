#include "GpuContractTests.hpp"

#include "input/pointer/fn/HandleDesktopPointerEvent.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyThermalColumnPairInspector(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr input::DesktopViewport viewport{1280, 720, 2560, 1440};
    constexpr float densityScale = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, densityScale, "ui/thermal-column-pair.rml") ||
        !inspector.initializeThermalColumnPairPreview()) {
        std::fprintf(stderr, "[thermal-column-pair] Could not initialize the native experiment.\n");
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        return false;
    }

    engine::world::SimulationWorldState worldState{};
    input::DesktopInputState inputState{};
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto number = [&](const char* identifier) {
        const auto text = content(identifier);
        char* end = nullptr;
        const double value = std::strtod(text.c_str(), &end);
        return end != text.c_str() ? value : std::numeric_limits<double>::quiet_NaN();
    };
    const auto click = [&](const char* identifier) {
        auto* button = document->GetElementById(identifier);
        if (button == nullptr) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        SDL_Event event{};
        event.button.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        event.button.button = SDL_BUTTON_LEFT;
        event.button.x = center.x / densityScale;
        event.button.y = center.y / densityScale;
        input::handleDesktopPointerEvent(event, inspector, worldState, inputState, viewport);
        const bool consumed = !inputState.globeLeftMouseDragging;
        event.button.type = SDL_EVENT_MOUSE_BUTTON_UP;
        input::handleDesktopPointerEvent(event, inspector, worldState, inputState, viewport);
        context->Update();
        return consumed;
    };
    const auto balanced = [&] {
        return std::abs(number("thermal-energy-residual")) < 0.001 && content("thermal-column-status").empty();
    };
    const auto snapshot = [&] {
        return std::array{content("thermal-elapsed-time"), content("thermal-first-surface-value"), content("thermal-second-surface-value"),
            content("thermal-first-upper-value"), content("thermal-first-lower-value"), content("thermal-second-upper-value"),
            content("thermal-second-lower-value"), content("thermal-lateral-energy"), content("thermal-emitted-energy")};
    };

    context->Update();
    const auto initial = snapshot();
    const bool ready = content("thermal-elapsed-time") == "0.00 d" && content("thermal-cell-size") == "7.25 m cells" &&
        number("thermal-first-lower-value") == 4000.0 && number("thermal-lateral-energy") == 0.0 && balanced();
    const bool early = click("thermal-time-ten-days") && content("thermal-elapsed-time") == "10.00 d" &&
        number("thermal-first-lower-value") < 4000.0 && number("thermal-second-lower-value") > 2053.15 &&
        number("thermal-lateral-energy") > 0.0 && number("thermal-emitted-energy") > 0.0 && balanced();
    const bool hundredDays = click("thermal-time-reset") && snapshot() == initial &&
        click("thermal-time-hundred-days") && content("thermal-elapsed-time") == "100.00 d" && balanced();
    const auto direct = snapshot();
    bool split = click("thermal-time-reset");
    for (int step = 0; step < 10; ++step) {
        split = click("thermal-time-ten-days") && split;
    }
    split = split && snapshot() == direct && balanced();
    const bool year = click("thermal-time-reset") && click("thermal-time-one-year") &&
        content("thermal-elapsed-time") == "365.25 d" && number("thermal-first-lower-value") < 2400.0 &&
        number("thermal-second-lower-value") > 2053.15 && balanced();
    std::printf("[thermal-column-pair] Ready %s, lateral and radiation %s, hundred days %s, partition %s, one year %s.\n",
        ready ? "PASS" : "FAIL", early ? "PASS" : "FAIL", hundredDays ? "PASS" : "FAIL",
        split ? "PASS" : "FAIL", year ? "PASS" : "FAIL");
    return ready && early && hundredDays && split && year;
}

} // namespace derivean::application::test
