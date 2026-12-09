#include "GpuContractTests.hpp"

#include "settled-cooling-inspector/fn/PublishSettledCooling.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

bool verifySettledCoolingInspector(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/settled-cooling.rml")) {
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
        return ui::publishSettledCooling(diagnosticHud, worldState.elapsedSimulationSeconds).has_value();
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
    const bool ready = content("settled-cooling-source-age") == "Start after 100 d of settling" &&
        content("settled-cooling-surface") == "2062.26 K" &&
        content("settled-cooling-radiated") == "0.00000e+00 J";
    const auto centerBefore = content("settled-cooling-center");
    const auto tenMetersBefore = content("settled-cooling-ten-meters");
    const bool afterDay = click("jump-one-day") && content("simulation-time") == "1.00 d" &&
        content("settled-cooling-surface") == "692.69 K" &&
        content("settled-cooling-one-meter") == "2034.41 K" &&
        content("settled-cooling-ten-meters") == tenMetersBefore && content("settled-cooling-center") == centerBefore &&
        content("settled-cooling-radiated") == "1.02157e+24 J" &&
        content("settled-cooling-stored-loss") == content("settled-cooling-radiated") &&
        std::abs(std::strtod(content("settled-cooling-balance").c_str(), nullptr)) < 1.0e-8;
    const bool reset = click("reset-time") && content("simulation-time") == "0.0 s" &&
        content("settled-cooling-surface") == "2062.26 K" &&
        content("settled-cooling-radiated") == "0.00000e+00 J";
    bool partitionInvariant = reset && click("jump-hundred-days");
    const auto hundredDayTemperature = content("settled-cooling-surface");
    const auto hundredDayRadiation = content("settled-cooling-radiated");
    partitionInvariant = partitionInvariant && click("reset-time");
    for (int jump = 0; jump < 10 && partitionInvariant; ++jump) {
        partitionInvariant = click("jump-ten-days");
    }
    partitionInvariant &= content("simulation-time") == "100.00 d" &&
        content("settled-cooling-surface") == hundredDayTemperature &&
        content("settled-cooling-radiated") == hundredDayRadiation;
    const bool passed = ready && afterDay && reset && partitionInvariant;
    std::printf("[test] Settled mixture cooling profile, one-day radiation, reset and time partition: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
