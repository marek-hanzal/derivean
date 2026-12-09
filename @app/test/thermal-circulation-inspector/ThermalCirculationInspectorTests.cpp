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

bool verifyThermalCirculationInspector(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr input::DesktopViewport viewport{1280, 720, 2560, 1440};
    constexpr float densityScale = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, densityScale, "ui/thermal-circulation.rml") ||
        !inspector.initializeThermalCirculationPreview()) {
        std::fprintf(stderr, "[thermal-circulation] Could not initialize the native experiment.\n");
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    auto* upperInterface = document == nullptr ? nullptr : document->GetElementById("circulation-upper-interface");
    auto* lowerInterface = document == nullptr ? nullptr : document->GetElementById("circulation-lower-interface");
    auto* diagram = document == nullptr ? nullptr : document->GetElementById("circulation-diagram");
    if (upperInterface == nullptr || lowerInterface == nullptr || diagram == nullptr) {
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
        return consumed && button->IsClassSet("circulation-selected") && content("circulation-status").empty();
    };

    context->Update();
    const float midpoint = upperInterface->GetAbsoluteOffset(Rml::BoxArea::Border).x;
    const auto mass = content("circulation-mass");
    const bool equal = click("circulation-forty-days") && number("circulation-head") == 0.0 && number("circulation-travel") == 0.0 &&
        number("circulation-speed") == 0.0 && content("circulation-direction") == "At rest";
    const bool release = click("circulation-release") && click("circulation-left-warmer") &&
        number("circulation-head") > 1200.0 && number("circulation-speed") == 0.0;
    const bool startup = click("circulation-startup") && number("circulation-speed") > 2.0 && number("circulation-speed") < 2.5;
    const bool afterDay = click("circulation-one-day") && number("circulation-travel") > 30.0 && number("circulation-travel") < 31.0;
    const bool afterTenDays = click("circulation-ten-days") && number("circulation-travel") > 306.0 && number("circulation-travel") < 309.0 &&
        number("circulation-viscous-heat") > 0.0 && std::abs(number("circulation-energy-residual")) < 1e-12 && mass == content("circulation-mass") &&
        upperInterface->GetAbsoluteOffset(Rml::BoxArea::Border).x > midpoint && lowerInterface->GetAbsoluteOffset(Rml::BoxArea::Border).x < midpoint &&
        content("circulation-direction") == "Left rises";
    const auto travel = content("circulation-travel");
    const auto heat = content("circulation-viscous-heat");
    const double startupLeftTemperature = number("circulation-left-temperature");
    const double startupRightTemperature = number("circulation-right-temperature");
    const double startupSpeed = number("circulation-speed");
    const bool reversed = click("circulation-right-warmer") && content("circulation-direction") == "Right rises" &&
        travel == content("circulation-travel") && heat == content("circulation-viscous-heat") && mass == content("circulation-mass") &&
        upperInterface->GetAbsoluteOffset(Rml::BoxArea::Border).x < midpoint && lowerInterface->GetAbsoluteOffset(Rml::BoxArea::Border).x > midpoint;
    const bool advected = click("circulation-left-warmer") && click("circulation-twenty-days") &&
        diagram->IsClassSet("circulation-interfaces-in-legs") &&
        number("circulation-left-temperature") < startupLeftTemperature &&
        number("circulation-right-temperature") > startupRightTemperature &&
        number("circulation-speed") > 0.0 && number("circulation-speed") < startupSpeed &&
        number("circulation-travel") > 543.0 && number("circulation-travel") < 546.0 &&
        std::abs(number("circulation-energy-residual")) < 1e-12 && mass == content("circulation-mass");
    const double earlierSpeed = number("circulation-speed");
    const auto earlierTravel = content("circulation-travel");
    const double earlierTemperatureGap = number("circulation-left-temperature") - number("circulation-right-temperature");
    const bool later = click("circulation-forty-days") &&
        number("circulation-left-temperature") - number("circulation-right-temperature") < earlierTemperatureGap &&
        number("circulation-speed") < earlierSpeed && number("circulation-speed") > 0.0 && mass == content("circulation-mass") &&
        std::abs(number("circulation-energy-residual")) < 1e-12;
    const auto leftAtFortyDays = content("circulation-left-temperature");
    const auto rightAtFortyDays = content("circulation-right-temperature");
    const auto speedAtFortyDays = content("circulation-speed");
    const bool advectedReversed = click("circulation-right-warmer") && content("circulation-direction") == "Right rises" &&
        leftAtFortyDays == content("circulation-right-temperature") && rightAtFortyDays == content("circulation-left-temperature") &&
        speedAtFortyDays == content("circulation-speed");
    const bool restored = click("circulation-release") && number("circulation-speed") == 0.0 && number("circulation-travel") == 0.0 &&
        !diagram->IsClassSet("circulation-interfaces-in-legs") && upperInterface->GetAbsoluteOffset(Rml::BoxArea::Border).x == midpoint;
    std::printf("[thermal-circulation] Equal %s, release %s, startup %s, one day %s, ten days %s (%s), reversed %s, reset %s.\n",
        equal ? "PASS" : "FAIL", release ? "PASS" : "FAIL", startup ? "PASS" : "FAIL", afterDay ? "PASS" : "FAIL",
        afterTenDays ? "PASS" : "FAIL", travel.c_str(), reversed ? "PASS" : "FAIL", restored ? "PASS" : "FAIL");
    std::printf("[thermal-circulation] 20 days %s (%.3f µm/s, %s), 40 days %s (%s, %s at %s), advection reversed %s.\n",
        advected ? "PASS" : "FAIL", earlierSpeed, earlierTravel.c_str(), later ? "PASS" : "FAIL", leftAtFortyDays.c_str(), rightAtFortyDays.c_str(),
        speedAtFortyDays.c_str(), advectedReversed ? "PASS" : "FAIL");
    return equal && release && startup && afterDay && afterTenDays && reversed && restored && advected && later && advectedReversed;
}

} // namespace derivean::application::test
