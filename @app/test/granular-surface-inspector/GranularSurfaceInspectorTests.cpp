#include "GpuContractTests.hpp"

#include "granular-surface-lab/constant/GranularSurfaceLabReference.hpp"
#include "granular-surface-view/service/GranularSurfaceView.hpp"
#include "input/pointer/fn/HandleDesktopPointerEvent.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace derivean::application::test {

bool verifyGranularSurfaceInspector(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr input::DesktopViewport viewport{1280, 720, 2560, 1440};
    constexpr float densityScale = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, densityScale, "ui/granular-surface-lab.rml") ||
        !inspector.initializeGranularSurfacePreview()) {
        std::fprintf(stderr, "[granular-surface] Could not initialize the native lab.\n");
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    auto* profile = document == nullptr ? nullptr :
        dynamic_cast<ui::GranularSurfaceView*>(document->GetElementById("granular-surface-profile"));
    if (profile == nullptr) {
        return false;
    }

    engine::world::SimulationWorldState worldState{};
    input::DesktopInputState inputState{};
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto click = [&](const char* identifier) {
        auto* button = document->GetElementById(identifier);
        if (button == nullptr) {
            return false;
        }
        const auto center = button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border);
        SDL_Event pointerEvent{};
        pointerEvent.button.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        pointerEvent.button.button = SDL_BUTTON_LEFT;
        pointerEvent.button.x = center.x / densityScale;
        pointerEvent.button.y = center.y / densityScale;
        input::handleDesktopPointerEvent(pointerEvent, inspector, worldState, inputState, viewport);
        const bool consumedDown = !inputState.globeLeftMouseDragging;
        pointerEvent.button.type = SDL_EVENT_MOUSE_BUTTON_UP;
        input::handleDesktopPointerEvent(pointerEvent, inspector, worldState, inputState, viewport);
        context->Update();
        return consumedDown;
    };
    const auto balanced = [&] {
        const auto residualText = content("granular-surface-energy-residual");
        char* end = nullptr;
        const double residual = std::strtod(residualText.c_str(), &end);
        return content("granular-surface-mass") == "250.000 g" && end != residualText.c_str() && std::abs(residual) < 1e-14;
    };
    const auto atStep = [&](const char* step, const char* centerHeight, const char* phase) {
        return content("granular-surface-step") == step && content("granular-surface-center") == centerHeight &&
            content("granular-surface-phase") == phase && balanced();
    };

    context->Update();
    const auto size = profile->GetBox().GetSize(Rml::BoxArea::Content);
    const bool ready = atStep("0", "119.41 mm", "Ready") && size.x > 320.0f && size.y > 320.0f;
    const bool stepped = click("step-granular-surface") && atStep("1", "78.88 mm", "Relaxing") &&
        click("step-granular-surface") && atStep("2", "62.00 mm", "Relaxing");
    const bool reachedRest = click("settle-granular-surface");
    const auto settledStep = content("granular-surface-step");
    const auto numericalStep = std::strtoul(settledStep.c_str(), nullptr, 10);
    const bool settled = reachedRest && numericalStep > 2 && numericalStep <= simulation::granularSurfaceLab::granularLabStepBudget &&
        atStep(settledStep.c_str(), "41.44 mm", "Settled") &&
        content("granular-surface-friction") == "58.709 mJ" &&
        click("step-granular-surface") && atStep(settledStep.c_str(), "41.44 mm", "Settled");
    const bool turned = click("turn-granular-surface-left") && atStep(settledStep.c_str(), "41.44 mm", "Settled") &&
        click("turn-granular-surface-right") && atStep(settledStep.c_str(), "41.44 mm", "Settled");
    const bool reset = click("reset-granular-surface") && atStep("0", "119.41 mm", "Ready") &&
        content("granular-surface-friction") == "0.000 mJ";
    const bool inclineStarts = click("select-inclined-granular-bed") && atStep("0", "119.41 mm", "Ready") &&
        content("granular-surface-downhill") == "0.00 mm" &&
        click("step-granular-surface") && atStep("1", "78.88 mm", "Relaxing") &&
        content("granular-surface-downhill") == "0.86 mm";
    const bool inclineSettles = click("settle-granular-surface") && content("granular-surface-phase") == "Settled" &&
        content("granular-surface-center") == "30.93 mm" && content("granular-surface-downhill") == "8.84 mm" &&
        content("granular-surface-friction") == "69.779 mJ" && balanced();
    const bool inclineReset = click("reset-granular-surface") && atStep("0", "119.41 mm", "Ready") &&
        click("step-granular-surface") && content("granular-surface-downhill") == "0.86 mm";
    const bool switchesToFlat = click("select-flat-granular-bed") && atStep("0", "119.41 mm", "Ready") &&
        click("step-granular-surface") && content("granular-surface-downhill") == "0.00 mm" && balanced();
    std::printf("[granular-surface] Ready %s, step %s, settle %s, rotation %s, reset %s, inclined bed %s, flat restore %s.\n",
        ready ? "PASS" : "FAIL", stepped ? "PASS" : "FAIL", settled ? "PASS" : "FAIL", turned ? "PASS" : "FAIL",
        reset ? "PASS" : "FAIL", inclineStarts && inclineSettles && inclineReset ? "PASS" : "FAIL",
        switchesToFlat ? "PASS" : "FAIL");
    return ready && stepped && settled && turned && reset && inclineStarts && inclineSettles && inclineReset && switchesToFlat;
}

} // namespace derivean::application::test
