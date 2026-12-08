#include "GpuContractTests.hpp"

#include "input/pointer/fn/HandleDesktopPointerEvent.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

namespace derivean::application::test {

bool verifyThermalBuoyancyInspector(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr input::DesktopViewport viewport{1280, 720, 2560, 1440};
    constexpr float densityScale = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, densityScale, "ui/thermal-buoyancy.rml") ||
        !inspector.initializeThermalBuoyancyPreview()) {
        std::fprintf(stderr, "[thermal-buoyancy] Could not initialize the native experiment.\n");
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
        return consumed && button->IsClassSet("buoyancy-selected") && content("buoyancy-status").empty();
    };

    context->Update();
    const double ambientTemperature = number("buoyancy-ambient-temperature");
    const double ambientDensity = number("buoyancy-ambient-density");
    const double buoyantForce = number("buoyancy-pressure-force");
    const double pressureDifference = number("buoyancy-pressure-difference");
    const auto neutral = [&] {
        return number("buoyancy-sample-temperature") == ambientTemperature && number("buoyancy-sample-density") == ambientDensity &&
            number("buoyancy-weight") == buoyantForce && content("buoyancy-net-force") == "0.00 kN" &&
            content("buoyancy-direction") == "Balanced";
    };
    const auto samePressure = [&] {
        return number("buoyancy-pressure-force") == buoyantForce && number("buoyancy-pressure-difference") == pressureDifference;
    };
    const bool ready = neutral() && ambientDensity == 3000.0 && number("buoyancy-cell-side") == 7.25 &&
        number("buoyancy-center-depth") == 10.88 && pressureDifference > 110.0 && pressureDifference < 120.0;
    const bool warmSelected = click("buoyancy-warmer");
    const double warmForce = number("buoyancy-net-force");
    const bool warmer = warmSelected && samePressure() && warmForce > 32.0 && warmForce < 33.0 &&
        number("buoyancy-sample-temperature") > ambientTemperature && number("buoyancy-sample-density") < ambientDensity &&
        number("buoyancy-weight") < buoyantForce && content("buoyancy-direction") == "↑ Outward";
    const bool cooler = click("buoyancy-cooler") && samePressure() && number("buoyancy-net-force") == -warmForce &&
        number("buoyancy-sample-temperature") < ambientTemperature && number("buoyancy-sample-density") > ambientDensity &&
        number("buoyancy-weight") > buoyantForce && content("buoyancy-direction") == "↓ Inward";
    const bool restored = click("buoyancy-neutral") && neutral() && samePressure();
    std::printf("[thermal-buoyancy] Neutral %s, warmer %s (%+.2f kN), cooler %s, restored %s.\n",
        ready ? "PASS" : "FAIL", warmer ? "PASS" : "FAIL", warmForce, cooler ? "PASS" : "FAIL", restored ? "PASS" : "FAIL");
    return ready && warmer && cooler && restored;
}

} // namespace derivean::application::test
