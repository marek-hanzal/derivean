#include "GpuContractTests.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-heating/fn/BuildSurfaceHeatingPatch.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
#include "planet-temperature-map/schema/PlanetTemperatureMap.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

namespace derivean::application::test {

bool verifySurfaceHeatingControls(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::postImpact;
    constexpr float pixelDensity = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2880U, 1800U, pixelDensity, "ui/planet-surface.rml") ||
        !inspector.initializeSurfaceHeatingControls() || !inspector.initializeSurfaceShearControls()) return false;
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (!document) return false;

    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document->GetElementById(identifier);
        if (!button) return false;
        const auto center = (button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border)) /
            pixelDensity;
        const bool pressed = inspector.processMouseButtonDown(center.x, center.y, 0);
        const bool released = inspector.processMouseButtonUp(center.x, center.y, 0);
        return pressed && released;
    };
    constexpr double hundredDays = 100.0 * 86400.0;
    const auto cooling = evaluateSurfaceCooling({hundredDays, MantleConvection::Disabled});
    if (!cooling || !click("surface-center-conduction") || inspector.takeSurfaceHeatingSelection() != MantleConvection::Disabled) {
        std::fprintf(stderr, "[surface-heating] Center supply button failed.\n");
        return false;
    }
    const auto patch = buildSurfaceHeatingPatch(engine::surfaceExplorer::SurfaceExplorer{}, *cooling);
    inspector.publishSurfaceHeating(*cooling, patch.relief);
    const bool contractionReadout = document->GetElementById("surface-center-rim-elevation")->GetInnerRML() == "-0.0625 m" &&
        document->GetElementById("surface-center-solid-shrinkage")->GetInnerRML() == "0.0219 m³/m²";
    const bool propagationReadout = document->GetElementById("crust-fracture-depth")->GetInnerRML() == "12.50 / 12.50 cm" &&
        document->GetElementById("crust-fracture-ages")->GetInnerRML() == "6.19 d / 23.71 d" &&
        document->GetElementById("crust-fracture-transfer")->GetInnerRML() == "+0.253 MPa" &&
        document->GetElementById("crust-fracture-work")->GetInnerRML() == "39.375 mJ";
    const bool hotAndCold = document->GetElementById("surface-center-temperature")->GetInnerRML() !=
        document->GetElementById("surface-side-temperature")->GetInnerRML();
    const auto* freeTension = document->GetElementById("center-lid-free-tension");
    const auto* heldTension = document->GetElementById("center-lid-held-tension");
    const bool tensionReadout = freeTension && heldTension && !freeTension->GetInnerRML().empty() &&
        !heldTension->GetInnerRML().empty() && freeTension->GetInnerRML() != heldTension->GetInnerRML();
    const auto* bondState = document->GetElementById("center-bond-state");
    const auto* bondOpening = document->GetElementById("center-bond-opening");
    const auto* bondFractureEnergy = document->GetElementById("center-bond-fracture-energy");
    const auto* bondElasticEnergy = document->GetElementById("center-bond-elastic-energy");
    const bool bondReadout = bondState && bondOpening && bondFractureEnergy && bondElasticEnergy &&
        bondOpening->GetInnerRML() == "0.005 mm / 125 mm cell" &&
        bondState->GetInnerRML().starts_with("Broken at ") && bondFractureEnergy->GetInnerRML() == "19.688 / 0.000 mJ" &&
        bondFractureEnergy->GetInnerRML() == bondElasticEnergy->GetInnerRML();
    const bool resetSelection = click("surface-same-supply") &&
        inspector.takeSurfaceHeatingSelection() == MantleConvection::Enabled && !inspector.takeSurfaceHeatingSelection();
    inspector.publishSurfaceShear(makeSurfaceShearTrial(std::nullopt));
    const auto* shearButton = document->GetElementById("run-surface-shear");
    const auto* loadBondButton = document->GetElementById("load-surface-shear-bond");
    const bool disabledBeforeBreak = shearButton && shearButton->HasAttribute("disabled") &&
        loadBondButton && loadBondButton->HasAttribute("disabled");
    auto shear = makeSurfaceShearTrial(cooling->patch.centerLidBond.fractureAgeSeconds);
    inspector.publishSurfaceShear(shear);
    const bool initialForces =
        document->GetElementById("surface-shear-bond-force")->GetInnerRML() == "500.000 / 250.000 mN";
    const bool startsAfterBreak = click("run-surface-shear") && inspector.takeSurfaceShearRunRequest() == SurfaceShearRun::Flow &&
        !inspector.takeSurfaceShearRunRequest();
    startSurfaceShearTrial(shear, SurfaceShearRun::Flow);
    const bool advances = advanceSurfaceShearTrial(shear, 10.0);
    inspector.publishSurfaceShear(shear);
    const bool shearReadout = disabledBeforeBreak && initialForces && startsAfterBreak && advances && !shear.running &&
        document->GetElementById("surface-shear-status")->GetInnerRML() == "Complete" &&
        document->GetElementById("surface-shear-travel")->GetInnerRML() == "+3 / +3" &&
        document->GetElementById("surface-shear-bond-state")->GetInnerRML() == "Intact" &&
        document->GetElementById("surface-shear-heat")->GetInnerRML() == "26.285 mJ";
    const bool loadsBond = click("load-surface-shear-bond") && inspector.takeSurfaceShearRunRequest() == SurfaceShearRun::LoadToFailure;
    startSurfaceShearTrial(shear, SurfaceShearRun::LoadToFailure);
    const bool advancesAfterFailure = advanceSurfaceShearTrial(shear, 10.0);
    inspector.publishSurfaceShear(shear);
    const bool fractureReadout = loadsBond && advancesAfterFailure && !shear.running &&
        document->GetElementById("surface-shear-travel")->GetInnerRML() == "+3 / +2" &&
        document->GetElementById("surface-shear-bond-state")->GetInnerRML() == "Broken" &&
        document->GetElementById("surface-shear-fracture-work")->GetInnerRML() == "9.233 J";
    inspector.publishSurfaceLedge({});
    const bool ledgeUnavailable = document->GetElementById("surface-drop-state")->GetInnerRML() == "Not solid";
    const auto early = evaluateSurfaceCooling({86400.0, MantleConvection::Disabled});
    if (!early) return false;
    inspector.publishSurfaceLedge(early->ledge);
    const bool ledgeHeld = document->GetElementById("surface-drop-state")->GetInnerRML() == "Held by bond" &&
        document->GetElementById("surface-drop-layers")->GetInnerRML() == "0";
    inspector.publishSurfaceLedge(cooling->ledge);
    const bool dropReadout = ledgeUnavailable && ledgeHeld &&
        document->GetElementById("surface-drop-state")->GetInnerRML() == "Landed" &&
        document->GetElementById("surface-drop-layers")->GetInnerRML() == "1 (6.25 cm)" &&
        document->GetElementById("surface-drop-heat")->GetInnerRML() == "2.705 J";
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    render::world::PlanetTemperatureMap legend{};
    legend.minimumKelvin = 100.0;
    legend.maximumKelvin = 110.0;
    const auto* shearCard = document->GetElementById("surface-shear-card");
    if (!shearCard) return false;
    inspector.publishPlanetMap(true, NaturalSurface, legend, 102.0);
    const bool thermalSelect = click("overlay-thermal-state") && inspector.consumePendingOrbitalDiagnosticOverlayMode() == ThermalState;
    const bool shearHiddenOnSurfaceMap = !shearCard->IsVisible();
    inspector.publishPlanetMap(true, ThermalState, legend, 102.0);
    const bool mapReadout = thermalSelect && document->GetElementById("overlay-thermal-state")->IsClassSet("is-active") &&
        document->GetElementById("surface-map-temperature-range")->GetInnerRML() == "Δ 10.000 K" &&
        document->GetElementById("surface-map-temperature-here")->GetInnerRML() == "Here 102.000 K" &&
        click("overlay-natural-surface") && inspector.consumePendingOrbitalDiagnosticOverlayMode() == NaturalSurface;
    const bool shearHiddenOnThermalMap = !shearCard->IsVisible();
    inspector.publishPlanetMap(false, NaturalSurface, legend, 102.0);
    context->Update();
    const bool shearCardVisibility = shearHiddenOnSurfaceMap && shearHiddenOnThermalMap && shearCard->IsVisible();
    const bool passed = hotAndCold && tensionReadout && bondReadout && resetSelection && shearReadout && fractureReadout &&
        dropReadout && contractionReadout && propagationReadout && mapReadout && shearCardVisibility;
    std::printf("[surface-heating] Clicks and distinct surface readouts: %s (shear=%d fracture=%d ledge=%d shear card visibility=%d)\n",
        passed ? "PASS" : "FAIL", shearReadout, fractureReadout, dropReadout, shearCardVisibility);
    return passed;
}

} // namespace derivean::application::test
