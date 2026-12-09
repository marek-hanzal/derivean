#include "GpuContractTests.hpp"

#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "settling-enthalpy-inspector/fn/PublishCoupledSettling.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyCoupledSettlingInspector(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/coupled-settling.rml")) {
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
        return ui::publishCoupledSettling(diagnosticHud, worldState.elapsedSimulationSeconds);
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
    auto* time = document->GetElementById("simulation-time");
    auto* innerTemperature = document->GetElementById("coupled-inner-temperature");
    auto* outerTemperature = document->GetElementById("coupled-outer-temperature");
    auto* movedIron = document->GetElementById("coupled-iron-inward");
    auto* depositedHeat = document->GetElementById("coupled-heat-deposited");
    auto* gravityReleased = document->GetElementById("coupled-gravity-released");
    const bool passed = time && innerTemperature && outerTemperature && movedIron && depositedHeat && gravityReleased &&
        innerTemperature->GetInnerRML() == "2053.15 K" && outerTemperature->GetInnerRML() == "2053.15 K" &&
        movedIron->GetInnerRML() == "0.0000e+00 kg" && click("jump-one-day") && time->GetInnerRML() == "1.00 d" &&
        innerTemperature->GetInnerRML() == "2055.48 K" && outerTemperature->GetInnerRML() == "2055.61 K" &&
        movedIron->GetInnerRML() == "2.2912e+21 kg" && depositedHeat->GetInnerRML() == "1.3656e+26 J" &&
        gravityReleased->GetInnerRML() == depositedHeat->GetInnerRML() &&
        click("reset-time") && time->GetInnerRML() == "0.0 s" && depositedHeat->GetInnerRML() == "0.0000e+00 J";
    std::printf("[test] Coupled settling inspector initial, jump and reset: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
