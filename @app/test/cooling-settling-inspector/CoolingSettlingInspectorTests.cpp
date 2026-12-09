#include "GpuContractTests.hpp"

#include "cooling-settling-inspector/fn/PublishCoolingSettlingSphere.hpp"
#include "cooling-settling-inspector/service/CoolingSettlingPreviewWorker.hpp"
#include "cooling-settling-sphere/constant/ReferenceCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/fn/EvaluateCoolingSettlingSphere.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "time-jump/fn/ApplyDirectTimeJump.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <thread>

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
    ui::CoolingSettlingPreviewWorker worker;
    const auto click = [&](const char* identifier, bool background = false) {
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
        return background ? ui::updateCoolingSettlingPreview(diagnosticHud, worker, worldState, true) : publish();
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
    const auto waitForPublication = [&] {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
        while (!content("coupled-sphere-pending").empty()) {
            if (std::chrono::steady_clock::now() >= deadline ||
                !ui::updateCoolingSettlingPreview(diagnosticHud, worker, worldState, false)) {
                return false;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        return true;
    };
    const bool resetDuringJump = click("jump-one-hour", true) && content("simulation-time") == "0.0 s" &&
        !content("coupled-sphere-pending").empty() && click("reset-time", true) && waitForPublication() &&
        content("simulation-time") == "0.0 s" && content("coupled-sphere-solid-layer") == "0.00 mm";
    const bool solidLayer = click("jump-ten-minutes", true) && waitForPublication() &&
        content("simulation-time") == "600.0 s" && content("coupled-sphere-solid-layer") == "1.40 cm" &&
        content("coupled-sphere-phase-plot").find("sphere-solid-boundary") != Rml::String::npos;
    using namespace simulation::coolingSettlingSphere;
    auto neutralConfiguration = referenceCoolingSettlingMixture;
    neutralConfiguration.sphere.material.dispersedDensityKilogramsPerCubicMeter =
        neutralConfiguration.sphere.material.carrierDensityKilogramsPerCubicMeter;
    const auto neutralRadiation = evaluateCoolingSettlingSphere(neutralConfiguration, 1.0,
        referenceCoupledConductivityWattsPerMeterKelvin, referenceCoupledEmissivity);
    bool radiationBalanceVisible = false;
    if (neutralRadiation && neutralRadiation->depositedHeatJoules == 0.0 && neutralRadiation->emittedJoules > 0.0) {
        diagnosticHud.updateCoolingSettlingSphere(*neutralRadiation);
        const auto balanceText = content("coupled-sphere-energy-error");
        char* end = nullptr;
        const double balance = std::strtod(balanceText.c_str(), &end);
        radiationBalanceVisible = end != balanceText.c_str() && *end == '\0' && std::abs(balance) < 1.0e-8;
    }
    const bool passed = initial && second && later && reset && resetDuringJump && solidLayer && radiationBalanceVisible;
    std::printf("[test] Whole-sphere cooling shows a solid layer and supports resetting background jumps: %s\n", passed ? "PASS" : "FAIL");
    return passed;
}

bool verifyCoolingSettlingComparison(const render::device::GraphicsDevice& graphicsDevice) {
    input::DesktopViewport viewport{1280, 720, 1280U, 720U};
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, viewport.pixelWidth, viewport.pixelHeight, 1.0f,
            "ui/cooling-settling-convection.rml") || !ui::publishCoolingSettlingSphere(inspector, 0.0, true)) {
        return false;
    }
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    auto* hourButton = document == nullptr ? nullptr : document->GetElementById("jump-one-hour");
    if (hourButton == nullptr) {
        return false;
    }
    const auto content = [&](const char* identifier) {
        const auto* element = document->GetElementById(identifier);
        return element == nullptr ? Rml::String{} : element->GetInnerRML();
    };
    const auto value = [&](const char* identifier) {
        const auto reading = content(identifier);
        char* end = nullptr;
        const double number = std::strtod(reading.c_str(), &end);
        return end != reading.c_str() ? number : std::numeric_limits<double>::quiet_NaN();
    };
    const bool matchingStart = content("sphere-conductive-temperature") == content("sphere-convecting-temperature") &&
        value("sphere-convecting-temperature") > 1800.0 && value("sphere-convecting-convection-flux") == 0.0;
    engine::world::SimulationWorldState worldState{};
    worldState.isSimulationPaused = true;
    input::DesktopInputState inputState{};
    context->Update();
    const auto center = hourButton->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * hourButton->GetBox().GetSize(Rml::BoxArea::Border);
    SDL_Event event{};
    event.button.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    event.button.button = SDL_BUTTON_LEFT;
    event.button.x = center.x;
    event.button.y = center.y;
    input::handleDesktopEvent(event, nullptr, inspector, worldState, inputState, viewport);
    event.button.type = SDL_EVENT_MOUSE_BUTTON_UP;
    input::handleDesktopEvent(event, nullptr, inspector, worldState, inputState, viewport);
    engine::world::applyDirectTimeJump(worldState);
    ui::CoolingSettlingPreviewWorker worker{true};
    if (worldState.elapsedSimulationSeconds != 3600.0 ||
        !ui::updateCoolingSettlingPreview(inspector, worker, worldState, true) || content("coupled-sphere-pending").empty()) {
        return false;
    }
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (!content("coupled-sphere-pending").empty()) {
        if (std::chrono::steady_clock::now() >= deadline || !ui::updateCoolingSettlingPreview(inspector, worker, worldState, false)) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    const double conductiveTemperature = value("sphere-conductive-temperature");
    const double convectingTemperature = value("sphere-convecting-temperature");
    const double conductiveThickness = value("sphere-conductive-solid-layer");
    const double convectingThickness = value("sphere-convecting-solid-layer");
    const double peakFlux = value("sphere-convecting-convection-flux");
    const bool effectVisible = convectingTemperature - conductiveTemperature > 1.0 &&
        conductiveThickness - convectingThickness > 0.5 && peakFlux > 3500.0 && peakFlux < 4000.0 &&
        value("sphere-convecting-radiation") > value("sphere-conductive-radiation");
    const bool balanced = content("sphere-conductive-iron") == content("sphere-convecting-iron") &&
        content("sphere-conductive-silicate") == content("sphere-convecting-silicate") &&
        std::abs(value("sphere-conductive-energy-error")) < 1.0e-6 && std::abs(value("sphere-convecting-energy-error")) < 1.0e-6;
    std::printf("[test] First hour of coupled cooling: %.3f / %.3f K, %.3f / %.3f mm, convection %.1f W/m². Start %s, effect %s, balance %s.\n",
        conductiveTemperature, convectingTemperature, conductiveThickness, convectingThickness, peakFlux,
        matchingStart ? "PASS" : "FAIL", effectVisible ? "PASS" : "FAIL", balanced ? "PASS" : "FAIL");
    return matchingStart && effectVisible && balanced;
}

} // namespace derivean::application::test
