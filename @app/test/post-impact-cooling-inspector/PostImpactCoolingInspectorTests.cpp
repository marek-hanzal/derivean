#include "GpuContractTests.hpp"

#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <array>
#include <cstdio>

namespace derivean::application::test {

bool verifyPostImpactCoolingInspector(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f, "ui/post-impact-cooling.rml")) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (document == nullptr) {
        return false;
    }

    engine::world::SimulationWorldState worldState{};
    worldState.isSimulationPaused = true;
    input::DesktopInputState inputState{};
    const auto publish = [&] {
        engine::world::FrameDiagnosticReport report{
            .isSimulationPaused = worldState.isSimulationPaused,
            .worldElapsedSimulationClock = worldState.elapsedSimulationClock,
        };
        inspector.updateTelemetry(report);
        return inspector.publishPostImpactCooling(worldState.elapsedSimulationSeconds).has_value();
    };
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto snapshot = [&] {
        return std::array{content("simulation-time"), content("post-impact-cooling-surface"),
            content("post-impact-cooling-ten-meters"), content("post-impact-cooling-center"),
            content("post-impact-cooling-solid-depth"), content("post-impact-cooling-emitted"),
            content("post-impact-cooling-loss"), content("post-impact-cooling-balance")};
    };
    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document->GetElementById(identifier);
        if (button == nullptr) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        SDL_Event event{};
        event.button.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        event.button.button = SDL_BUTTON_LEFT;
        event.button.x = center.x;
        event.button.y = center.y;
        input::handleDesktopEvent(event, nullptr, inspector, worldState, inputState, viewport);
        event.button.type = SDL_EVENT_MOUSE_BUTTON_UP;
        input::handleDesktopEvent(event, nullptr, inspector, worldState, inputState, viewport);
        engine::world::applyDirectTimeJump(worldState);
        return publish();
    };

    if (!publish()) {
        return false;
    }
    const auto initial = snapshot();
    const bool ready = initial[0] == "0.0 s" && initial[1] == "4000.0 K" && initial[3] == "8794.1 K" &&
        initial[4] == "0.00 m" && initial[7] == "—";
    const bool oneDay = click("jump-one-day") && content("simulation-time") == "1.00 d" &&
        content("post-impact-cooling-surface") == "861.8 K" &&
        content("post-impact-cooling-center") == initial[3];
    const bool thousandYears = click("reset-time") && snapshot() == initial && click("jump-thousand-years") &&
        content("simulation-time") == "1.00 ky" && content("post-impact-cooling-solid-depth") == "99.44 m" &&
        content("post-impact-cooling-emitted") == content("post-impact-cooling-loss");
    bool sameAge = click("reset-time") && click("jump-hundred-days") && content("simulation-time") == "100.00 d";
    const auto direct = snapshot();
    sameAge = sameAge && click("reset-time");
    for (int jump = 0; sameAge && jump < 10; ++jump) {
        sameAge = click("jump-ten-days");
    }
    sameAge = sameAge && snapshot() == direct;
    std::printf("[post-impact-cooling] Start %s, 1 day %s, 1000 years %s, jump partition %s.\n",
        ready ? "PASS" : "FAIL", oneDay ? "PASS" : "FAIL", thousandYears ? "PASS" : "FAIL", sameAge ? "PASS" : "FAIL");
    return ready && oneDay && thousandYears && sameAge;
}

} // namespace derivean::application::test
