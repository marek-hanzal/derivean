#include "GpuContractTests.hpp"

#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "radial-segregation/constant/ReferenceRadialSegregation.hpp"
#include "radial-segregation/fn/EvaluateRadialSegregation.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifySegregationInspector(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::radialSegregation;
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/segregation.rml")) {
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
        const auto uniform = evaluateRadialSegregation(referenceRadialSegregation, worldState.elapsedSimulationSeconds);
        const auto seeded = evaluateRadialSegregation(referenceRadialSegregation, worldState.elapsedSimulationSeconds,
            referenceCompositionSeed);
        if (!uniform || !seeded) {
            return false;
        }
        diagnosticHud.updateTelemetry({
            .isSimulationPaused = worldState.isSimulationPaused,
            .worldElapsedSimulationClock = worldState.elapsedSimulationClock,
        });
        diagnosticHud.updateSegregation(*uniform, *seeded);
        return true;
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
    auto* uniformRadius = document->GetElementById("uniform-mean-iron-radius");
    auto* seededRadius = document->GetElementById("seeded-mean-iron-radius");
    auto* uniformPlot = document->GetElementById("uniform-composition-plot");
    auto* seededPlot = document->GetElementById("seeded-composition-plot");
    if (!time || !uniformRadius || !seededRadius || !uniformPlot || !seededPlot) {
        return false;
    }
    const auto initialUniform = uniformPlot->GetInnerRML();
    const auto initialSeeded = seededPlot->GetInnerRML();
    const bool validInitialProfiles = time->GetInnerRML() == "0.0 s" && initialUniform != initialSeeded &&
        uniformPlot->GetNumChildren() == static_cast<int>(2U * referenceRadialSegregation.shellCount) &&
        seededPlot->GetNumChildren() == uniformPlot->GetNumChildren();
    const bool advanced = click("jump-hundred-days") && worldState.elapsedSimulationSeconds == 100.0 * 86400.0 &&
        uniformRadius->GetInnerRML().ends_with("→ 4432.3 km") && seededRadius->GetInnerRML().ends_with("→ 4339.0 km") &&
        uniformPlot->GetInnerRML() != initialUniform && seededPlot->GetInnerRML() != initialSeeded;
    if (!advanced) {
        std::fprintf(stderr, "[test] Segregation readings at %s were %s and %s\n", time->GetInnerRML().c_str(),
            uniformRadius->GetInnerRML().c_str(), seededRadius->GetInnerRML().c_str());
    }
    const bool reset = click("reset-time") && worldState.elapsedSimulationSeconds == 0.0 &&
        uniformPlot->GetInnerRML() == initialUniform && seededPlot->GetInnerRML() == initialSeeded;
    const bool passed = validInitialProfiles && advanced && reset;
    std::printf("[test] Segregation inspector initial, jump and reset: %s %s %s\n",
        validInitialProfiles ? "PASS" : "FAIL", advanced ? "PASS" : "FAIL", reset ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
