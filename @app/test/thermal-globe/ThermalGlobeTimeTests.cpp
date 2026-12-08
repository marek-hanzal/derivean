#include "GpuContractTests.hpp"

#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "radiative-cooling/fn/EvaluateRadiativeCooling.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <cstdio>

namespace derivean::application::test {

bool verifyThermalGlobeTime(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud diagnosticHud;
    if (!diagnosticHud.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/thermal-globe.rml")) {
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
    constexpr simulation::radiativeCooling::ThermalReservoir reservoir{1.8e13, 8.0e9, 0.94};

    const auto publish = [&] {
        const auto state = simulation::radiativeCooling::evaluateRadiativeCooling(reservoir, worldState.elapsedSimulationSeconds);
        engine::world::FrameDiagnosticReport report{};
        report.worldElapsedSimulationClock = worldState.elapsedSimulationClock;
        report.isSimulationPaused = worldState.isSimulationPaused;
        report.planetDiagnostics.meanTemperatureKelvin = state.temperatureKelvin;
        diagnosticHud.updateTelemetry(report);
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
        publish();
        return true;
    };

    publish();
    auto* time = document->GetElementById("simulation-time");
    auto* temperature = document->GetElementById("thermal-globe-temperature");
    const bool passed = time != nullptr && temperature != nullptr &&
        time->GetInnerRML() == "0.0 s" && temperature->GetInnerRML() == "2250.0 K" &&
        click("jump-hundred-days") && worldState.elapsedSimulationSeconds == 100.0 * 86400.0 &&
        time->GetInnerRML() == "100.00 d" && temperature->GetInnerRML() != "2250.0 K" &&
        click("reset-time") && worldState.elapsedSimulationSeconds == 0.0 &&
        time->GetInnerRML() == "0.0 s" && temperature->GetInnerRML() == "2250.0 K" &&
        click("jump-thousand-years") && worldState.elapsedSimulationSeconds == 31'557'600'000.0 &&
        time->GetInnerRML() == "1.00 ky" && temperature->GetInnerRML() == "116.6 K";
    std::printf("[test] Thermal globe time controls, cooling and reset: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
