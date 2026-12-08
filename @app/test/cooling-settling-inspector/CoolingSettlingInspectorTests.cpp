#include "GpuContractTests.hpp"

#include "cooling-settling-inspector/fn/PublishCoolingSettlingSphere.hpp"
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

bool verifyCoolingSettlingInspector(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/cooling-settling-sphere.rml")) {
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
        return ui::publishCoolingSettlingSphere(diagnosticHud, worldState.elapsedSimulationSeconds);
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
    const auto initialPhase = content("coupled-sphere-phase-plot");
    const auto initialFlux = content("coupled-sphere-flux-plot");
    const bool initial = !initialPhase.empty() && !initialFlux.empty() &&
        content("coupled-sphere-shallow-melt") == "100.0%" && value("coupled-sphere-shallow-flux") > 4.0 &&
        value("coupled-sphere-deep-flux") > 4.0 && content("coupled-sphere-energy-to-space") == "0.0000e+00 J";
    const bool second = click("jump-one-second") && content("simulation-time") == "1.0 s" &&
        content("coupled-sphere-phase-plot") != initialPhase && content("coupled-sphere-flux-plot") != initialFlux &&
        content("coupled-sphere-shallow-melt") == "0.0%" && content("coupled-sphere-shallow-flux") == "0.000 kg/(m²·s)" &&
        content("coupled-sphere-deep-melt") == "100.0%" && value("coupled-sphere-deep-flux") > 4.0 &&
        value("coupled-sphere-surface-temperature") < 1705.0 && value("coupled-sphere-surface-temperature") > 1695.0 &&
        value("coupled-sphere-energy-to-space") > 0.0;
    const double emittedAtOneSecond = value("coupled-sphere-energy-to-space");
    const bool later = click("jump-ten-seconds") && content("simulation-time") == "11.0 s" &&
        value("coupled-sphere-energy-to-space") > emittedAtOneSecond;
    const bool reset = click("reset-time") && content("simulation-time") == "0.0 s" &&
        content("coupled-sphere-phase-plot") == initialPhase && content("coupled-sphere-flux-plot") == initialFlux;
    const bool passed = initial && second && later && reset;
    std::printf("[test] Whole-sphere cooling shows shallow arrest, deep flow and continued radiation: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
