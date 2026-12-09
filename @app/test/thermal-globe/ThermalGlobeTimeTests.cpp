#include "GpuContractTests.hpp"

#include "cooling-telemetry/fn/BuildCoolingDiagnostics.hpp"
#include "input/event/fn/HandleDesktopEvent.hpp"
#include "input/type/DesktopInputState.hpp"
#include "input/type/DesktopViewport.hpp"
#include "radial-cooling/constant/ReferenceRadialProbe.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"
#include "thermal-sphere/fn/BuildSphericalThermalReservoir.hpp"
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
    const auto sphere = simulation::thermalSphere::buildSphericalThermalReservoir(
        simulation::thermalSphere::referenceThermalSphere
    );

    const auto publish = [&] {
        const auto state = simulation::radialCooling::evaluateRadialCooling(
            simulation::thermalSphere::referenceThermalSphere, worldState.elapsedSimulationSeconds,
            simulation::radialCooling::referenceInteriorProbeDepthMeters
        );
        if (!state) {
            return false;
        }
        engine::world::FrameDiagnosticReport report{};
        report.worldElapsedSimulationClock = worldState.elapsedSimulationClock;
        report.isSimulationPaused = worldState.isSimulationPaused;
        report.radiatingBodyMassKilograms = sphere.massKilograms;
        report.radiatingSurfaceTemperatureKelvin = state->surface.temperatureKelvin;
        report.radiatingSurfaceMeltFraction = state->surfaceMeltFraction;
        report.interiorTemperatures = state->interior;
        report.convectiveHeat = state->convection;
        report.planetDiagnostics = ui::buildCoolingDiagnostics(*state, sphere.radiatingAreaSquareMeters);
        diagnosticHud.updateTelemetry(report);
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
    auto* temperature = document->GetElementById("thermal-globe-temperature");
    auto* meanTemperature = document->GetElementById("thermal-globe-mean-temperature");
    auto* mass = document->GetElementById("thermal-globe-mass");
    auto* subsurface = document->GetElementById("thermal-globe-probe-temperature");
    auto* center = document->GetElementById("thermal-globe-center-temperature");
    auto* surfaceMelt = document->GetElementById("thermal-globe-surface-melt-fraction");
    auto* subsurfaceMelt = document->GetElementById("thermal-globe-probe-melt-fraction");
    auto* solidDepth = document->GetElementById("thermal-globe-solid-surface-depth");
    auto* peakConvectiveFlux = document->GetElementById("thermal-globe-peak-convective-flux");
    auto* peakFluxDepth = document->GetElementById("thermal-globe-peak-convective-flux-depth");
    const bool passed = surfaceMelt != nullptr && subsurfaceMelt != nullptr && solidDepth != nullptr &&
        peakConvectiveFlux != nullptr && peakFluxDepth != nullptr && time != nullptr && temperature != nullptr && mass != nullptr &&
        meanTemperature != nullptr && subsurface != nullptr && center != nullptr &&
        mass->GetInnerRML() == "3.2496e+24 kg" &&
        time->GetInnerRML() == "0.0 s" && temperature->GetInnerRML() == "4000.0 K" &&
        meanTemperature->GetInnerRML() == "4000.0000 K" && surfaceMelt->GetInnerRML() == "100.0%" &&
        solidDepth->GetInnerRML() == "0.0 cm" && peakConvectiveFlux->GetInnerRML() == "0 W/m²" &&
        peakFluxDepth->GetInnerRML() == "—" && click("jump-one-day") && worldState.elapsedSimulationSeconds == 86400.0 &&
        time->GetInnerRML() == "1.00 d" && temperature->GetInnerRML() == "2017.7 K" &&
        surfaceMelt->GetInnerRML() == "94.9%" && subsurfaceMelt->GetInnerRML() == "100.0%" &&
        solidDepth->GetInnerRML() == "0.0 cm" && peakConvectiveFlux->GetInnerRML() == "9.4e+05 W/m²" &&
        peakFluxDepth->GetInnerRML() == "1.47 m" && meanTemperature->GetInnerRML() == "3999.9872 K" &&
        click("reset-time") &&
        click("jump-hundred-days") && worldState.elapsedSimulationSeconds == 100.0 * 86400.0 &&
        time->GetInnerRML() == "100.00 d" && temperature->GetInnerRML() == "2016.5 K" &&
        solidDepth->GetInnerRML() == "0.0 cm" && peakFluxDepth->GetInnerRML() == "22.5 m" &&
        click("reset-time") && worldState.elapsedSimulationSeconds == 0.0 &&
        time->GetInnerRML() == "0.0 s" && temperature->GetInnerRML() == "4000.0 K" &&
        click("jump-ten-years") && worldState.elapsedSimulationSeconds == 315'576'000.0 &&
        time->GetInnerRML() == "10.00 y" && temperature->GetInnerRML() == "2005.1 K" &&
        surfaceMelt->GetInnerRML() == "93.1%" && subsurfaceMelt->GetInnerRML() == "100.0%" &&
        click("reset-time") &&
        click("jump-thousand-years") && worldState.elapsedSimulationSeconds == 31'557'600'000.0 &&
        time->GetInnerRML() == "1.00 ky" && temperature->GetInnerRML() == "1175.6 K" &&
        surfaceMelt->GetInnerRML() == "0.0%" && solidDepth->GetInnerRML() == "0.8 cm";
    bool equivalentJumps = passed && click("reset-time") && click("jump-hundred-days");
    if (equivalentJumps) {
        const auto directTemperature = temperature->GetInnerRML();
        const auto directConvectiveFlux = peakConvectiveFlux->GetInnerRML();
        const auto directSolidDepth = solidDepth->GetInnerRML();
        equivalentJumps = click("reset-time");
        for (int jump = 0; equivalentJumps && jump < 10; ++jump) {
            equivalentJumps = click("jump-ten-days");
        }
        equivalentJumps = equivalentJumps && worldState.elapsedSimulationSeconds == 100.0 * 86400.0 &&
            temperature->GetInnerRML() == directTemperature && peakConvectiveFlux->GetInnerRML() == directConvectiveFlux &&
            solidDepth->GetInnerRML() == directSolidDepth;
    }
    std::printf("[test] Thermal globe time controls, cooling and reset: %s\n", passed ? "PASS" : "FAIL");
    std::printf("[test] Ten ten-day jumps match one hundred-day jump: %s\n", equivalentJumps ? "PASS" : "FAIL");
    return passed && equivalentJumps;
}

} // namespace derivean::application::test
