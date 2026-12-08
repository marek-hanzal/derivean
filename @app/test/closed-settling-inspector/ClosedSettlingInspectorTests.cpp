#include "GpuContractTests.hpp"

#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "closed-settling-inspector/fn/PublishClosedSettlingComparison.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>
#include <string>

namespace derivean::application::test {

bool verifyClosedSettlingInspector(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/closed-settling-sphere.rml")) {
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
        return ui::publishClosedSettlingComparison(diagnosticHud, worldState.elapsedSimulationSeconds);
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
    const auto hasPlot = [&](const char* identifier, int expectedChildren) {
        auto* plot = document->GetElementById(identifier);
        return plot != nullptr && plot->GetNumChildren() == expectedChildren && plot->GetBox().GetSize().x > 0.0f;
    };
    const bool ready = content("closed-sphere-seed") == "42" &&
        content("uniform-sphere-warmest-layer") == "2053.15 K throughout" &&
        content("uniform-sphere-deposited-heat") == "0.0000e+00 J" &&
        hasPlot("uniform-sphere-iron-profile", 256) && hasPlot("seeded-sphere-heat-profile", 128);
    const auto initialIron = content("uniform-sphere-iron-profile");
    const auto initialTemperature = content("seeded-sphere-temperature-profile");
    const auto initialInventory = content("closed-sphere-iron");
    const bool advanced = click("jump-hundred-days") && content("simulation-time") == "100.00 d" &&
        content("closed-sphere-iron") == initialInventory && !initialInventory.empty() &&
        content("uniform-sphere-iron-profile") != initialIron &&
        content("seeded-sphere-temperature-profile") != initialTemperature &&
        content("uniform-sphere-temperature-scale") == content("seeded-sphere-temperature-scale") &&
        content("uniform-sphere-heat-scale") == content("seeded-sphere-heat-scale") &&
        content("uniform-sphere-deposited-heat") != content("seeded-sphere-deposited-heat") &&
        content("seeded-sphere-deposited-heat") != "0.0000e+00 J";
    for (const char* prefix : {"uniform-sphere", "seeded-sphere"}) {
        const std::string key = prefix;
        std::printf("[test] %s after 100 d: mean iron radius %s, warmest %s, peak heat %s, total heat %s, residual %s\n",
            prefix, content((key + "-mean-iron-radius").c_str()).c_str(), content((key + "-warmest-layer").c_str()).c_str(),
            content((key + "-most-heated-layer").c_str()).c_str(), content((key + "-deposited-heat").c_str()).c_str(),
            content((key + "-conservation-error").c_str()).c_str());
    }
    const bool reset = click("reset-time") && content("simulation-time") == "0.0 s" &&
        content("uniform-sphere-iron-profile") == initialIron && content("seeded-sphere-temperature-profile") == initialTemperature &&
        content("uniform-sphere-deposited-heat") == "0.0000e+00 J";
    const bool passed = ready && advanced && reset;
    std::printf("[test] Closed settling sphere profiles, shared scales, time jump and reset: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
