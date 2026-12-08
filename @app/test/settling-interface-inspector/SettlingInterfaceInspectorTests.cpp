#include "GpuContractTests.hpp"

#include "settling-interface-inspector/fn/PublishSettlingInterfaceCooling.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

bool verifySettlingInterfaceInspector(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/settling-interface.rml")) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context != nullptr && context->GetNumDocuments() > 0 ? context->GetDocument(0) : nullptr;
    if (document == nullptr) {
        return false;
    }
    engine::world::SimulationWorldState worldState{};
    worldState.isSimulationPaused = true;
    input::DesktopInputState inputState{};
    const auto publish = [&] {
        diagnosticHud.updateTelemetry({
            .isSimulationPaused = worldState.isSimulationPaused,
            .worldElapsedSimulationClock = worldState.elapsedSimulationClock,
        });
        return ui::publishSettlingInterfaceCooling(diagnosticHud, worldState.elapsedSimulationSeconds);
    };
    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document->GetElementById(identifier);
        if (button == nullptr) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) +
            0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        SDL_Event event{};
        event.button.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        event.button.button = SDL_BUTTON_LEFT;
        event.button.x = center.x;
        event.button.y = center.y;
        input::handleDesktopEvent(event, nullptr, diagnosticHud, worldState, inputState, viewport);
        event.button.type = SDL_EVENT_MOUSE_BUTTON_UP;
        input::handleDesktopEvent(event, nullptr, diagnosticHud, worldState, inputState, viewport);
        engine::world::applyDirectTimeJump(worldState);
        return publish();
    };
    if (!publish()) {
        return false;
    }
    context->Update();
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto value = [&](const char* identifier) {
        return std::strtod(content(identifier).c_str(), nullptr);
    };
    const bool initial = content("interface-outer-depth") == "0–10 mm deep" &&
        content("interface-inner-depth") == "10–20 mm deep" && content("interface-outer-iron-melt") == "100.0%" &&
        content("interface-transferred") == "0.000 kg/m²" && value("interface-flow") > 4.0;
    const bool tenths = click("jump-tenth-second") && content("simulation-time") == "0.1 s" &&
        value("interface-transferred") > 0.0 && click("reset-time");
    const bool partial = click("jump-one-second") && click("jump-one-second") &&
        content("simulation-time") == "2.0 s" && content("interface-outer-temperature") == "1811.00 K" &&
        value("interface-outer-iron-melt") > 60.0 && value("interface-outer-iron-melt") < 70.0 &&
        value("interface-flow") > 1.0 && value("interface-flow") < 2.0;
    const bool frozen = click("jump-one-second") && content("simulation-time") == "3.0 s" &&
        content("interface-outer-iron-melt") == "0.0%" && value("interface-inner-iron-melt") > 0.0 &&
        content("interface-flow") == "0.000 kg/(m²·s)" && value("interface-outer-iron-stock") > 1.0;
    const auto flowAtFreeze = content("interface-transferred");
    const double emittedAtFreeze = value("interface-radiated");
    const bool later = click("jump-ten-seconds") && content("simulation-time") == "13.0 s" &&
        content("interface-transferred") == flowAtFreeze && value("interface-radiated") > emittedAtFreeze;
    const bool reset = click("reset-time") && content("simulation-time") == "0.0 s" &&
        content("interface-transferred") == "0.000 kg/m²" && content("interface-outer-iron-melt") == "100.0%";
    const bool passed = initial && tenths && partial && frozen && later && reset;
    std::printf("[test] Settling interface shows partial and frozen flow with continued cooling: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
