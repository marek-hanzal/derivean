#include "GpuContractTests.hpp"

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-heating/fn/BuildSurfaceHeatingPatch.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

#include <numbers>

namespace derivean::application::test {

bool verifySurfaceHeatingControls(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::postImpact;
    constexpr float pixelDensity = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2880U, 1800U, pixelDensity, "ui/planet-surface.rml") ||
        !inspector.initializeSurfaceHeatingControls() || !inspector.initializeSurfaceShearControls() ||
        !inspector.initializePlanetSurfaceInspector()) return false;
    auto* context = Rml::GetContext("derivean-diagnostics-overlay");
    auto* document = context == nullptr ? nullptr : context->GetDocument(0);
    if (!document) return false;

    const auto click = [&](const char* identifier) {
        context->Update();
        auto* button = document->GetElementById(identifier);
        if (!button || !button->IsVisible(true)) return false;
        for (auto* parent = button->GetParentNode(); parent; parent = parent->GetParentNode()) {
            if (parent->GetId() != "surface-inspector-scroll") continue;
            const float top = parent->GetAbsoluteOffset(Rml::BoxArea::Content).y;
            const float height = parent->GetClientHeight();
            const float buttonCenter = button->GetAbsoluteOffset(Rml::BoxArea::Border).y +
                0.5f * button->GetBox().GetSize(Rml::BoxArea::Border).y;
            if (buttonCenter <= top || buttonCenter >= top + height) {
                parent->SetScrollTop(parent->GetScrollTop() + buttonCenter - top - 0.5f * height);
                context->Update();
            }
            break;
        }
        const auto center = (button->GetAbsoluteOffset(Rml::BoxArea::Border) + 0.5f * button->GetBox().GetSize(Rml::BoxArea::Border)) /
            pixelDensity;
        const bool pressed = inspector.processMouseButtonDown(center.x, center.y, 0);
        const bool released = inspector.processMouseButtonUp(center.x, center.y, 0);
        if (!pressed || !released || context->GetHoverElement() != button) {
            const auto* hovered = context->GetHoverElement();
            std::fprintf(stderr, "[surface-heating] %s at %.1f,%.1f hit %s (%d/%d)\n", identifier,
                center.x, center.y, hovered ? hovered->GetId().c_str() : "(none)", pressed, released);
        }
        return pressed && released;
    };
    if (!click("surface-inspect-toggle") || inspector.takePlanetSurfaceInspectorVisibilityChange() != true ||
        !click("surface-inspect-experiments")) return false;
    constexpr double hundredDays = 100.0 * 86400.0;
    const auto cooling = evaluateSurfaceCooling({{hundredDays}, MantleConvection::Disabled});
    if (!cooling || !click("surface-center-conduction") || inspector.takeSurfaceHeatingSelection() != MantleConvection::Disabled) {
        std::fprintf(stderr, "[surface-heating] Center supply button failed.\n");
        return false;
    }
    const auto patch = buildSurfaceHeatingPatch(engine::surfaceExplorer::SurfaceExplorer{}, *cooling);
    inspector.publishSurfaceHeating(*cooling, patch.relief);
    const bool contractionReadout = document->GetElementById("surface-center-rim-elevation")->GetInnerRML() == "+0.0000 m" &&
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
    const auto early = evaluateSurfaceCooling({{86400.0}, MantleConvection::Disabled});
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
    render::world::PlanetSurfaceMap legend{};
    legend.temperature.minimum = 100.0;
    legend.temperature.maximum = 110.0;
    legend.temperature.values[0] = 102.0;
    legend.elevation.minimum = -0.000033;
    legend.elevation.maximum = -0.000012;
    legend.elevation.values[0] = -0.000025;
    auto* sizeCard = document->GetElementById("surface-planet-size");
    const auto* shearCard = document->GetElementById("surface-shear-card");
    if (!sizeCard || !shearCard) return false;
    const bool jumpClicked = click("jump-hundred-thousand-years");
    const auto jump = inspector.consumePendingTimeControl();
    const bool longJump = jumpClicked && jump && jump->action == orbit::DesktopTimeControl::Action::Jump &&
        jump->durationSeconds == 100000.0 * orbit::secondsPerJulianYear;
    inspector.publishPlanetMap(true, NaturalSurface, legend, 0);
    if (!inspector.initializeImpactSeedControls() || !click("surface-inspect-planet")) return false;
    inspector.publishPostImpactPlanetOrigin({43U, 3757.0, 4243.0});
    const auto* originCard = document->GetElementById("surface-impact-origin");
    context->Update();
    const bool originReadout = originCard && originCard->IsVisible(true) &&
        document->GetElementById("impact-seed")->GetInnerRML() == "43" &&
        document->GetElementById("impact-initial-surface-temperature")->GetInnerRML() == "3757–4243 K" &&
        document->GetElementById("impact-core-mass-share")->GetInnerRML() == "32.5% by mass" &&
        click("previous-impact-seed") && inspector.takeImpactSeedStep() == ImpactSeedStep::Previous &&
        click("next-impact-seed") && inspector.takeImpactSeedStep() == ImpactSeedStep::Next;

    inspector.publishPlanetSize({});
    context->Update();
    auto* mapLayers = document->GetElementById("surface-map-layers");
    auto* sizeChange = document->GetElementById("planet-circumference-change");
    if (!mapLayers || !sizeChange) return false;
    const auto layersOffset = mapLayers->GetAbsoluteOffset(Rml::BoxArea::Border);
    const auto sizeOffset = sizeCard->GetAbsoluteOffset(Rml::BoxArea::Border);
    const auto sizeBounds = sizeCard->GetBox().GetSize(Rml::BoxArea::Border);
    const auto changeOffset = sizeChange->GetAbsoluteOffset(Rml::BoxArea::Border);
    const auto changeBounds = sizeChange->GetBox().GetSize(Rml::BoxArea::Border);
    const bool sizeAtImpact = sizeCard->IsVisible(true) &&
        sizeOffset.x + sizeBounds.x < layersOffset.x &&
        changeOffset.x + changeBounds.x <= sizeOffset.x + sizeBounds.x &&
        changeOffset.y + changeBounds.y <= sizeOffset.y + sizeBounds.y &&
        document->GetElementById("planet-reference-radius")->GetInnerRML() == "6371 km" &&
        document->GetElementById("planet-equivalent-radius")->GetInnerRML() == "6371.000 km" &&
        document->GetElementById("planet-equivalent-circumference")->GetInnerRML() == "40030.174 km" &&
        document->GetElementById("planet-circumference-change")->GetInnerRML() == "+0.00 m";
    constexpr double referenceRadius = surfaceRadiusMeters;
    const auto volumeChangeForRadius = [](double radiusChangeMeters) {
        const double cooledRadius = referenceRadius + radiusChangeMeters;
        return (4.0 * std::numbers::pi / 3.0) * radiusChangeMeters *
            (cooledRadius * cooledRadius + cooledRadius * referenceRadius + referenceRadius * referenceRadius);
    };
    PostImpactPlanetCooling cooled{};
    cooled.solidLidVolumeChangeCubicMeters = volumeChangeForRadius(-100.0);
    inspector.publishPlanetSize(cooled);
    const bool sizeAfterCooling = document->GetElementById("planet-equivalent-radius")->GetInnerRML() == "6370.900 km" &&
        document->GetElementById("planet-equivalent-circumference")->GetInnerRML() == "40029.545 km" &&
        document->GetElementById("planet-circumference-change")->GetInnerRML() == "-628.32 m";

    cooled.solidLidVolumeChangeCubicMeters = volumeChangeForRadius(-0.0001);
    inspector.publishPlanetSize(cooled);
    const bool smallSizeChange = document->GetElementById("planet-circumference-change")->GetInnerRML() == "-0.628 mm";
    const bool thermalSelect = click("overlay-thermal-state") && inspector.consumePendingOrbitalDiagnosticOverlayMode() == ThermalState;
    const bool shearHiddenOnSurfaceMap = !shearCard->IsVisible(true);
    inspector.publishPlanetMap(true, ThermalState, legend, 0);
    const bool mapReadout = thermalSelect && document->GetElementById("overlay-thermal-state")->IsClassSet("is-active") &&
        document->GetElementById("surface-map-range")->GetInnerRML() == "Δ 10.000 K" &&
        document->GetElementById("surface-map-here")->GetInnerRML() == "Here 102.000 K" &&
        click("overlay-cooling-relief") && inspector.consumePendingOrbitalDiagnosticOverlayMode() == CoolingRelief;
    const bool shearHiddenOnThermalMap = !shearCard->IsVisible(true);
    inspector.publishPlanetMap(true, CoolingRelief, legend, 0);
    const bool reliefReadout = document->GetElementById("overlay-cooling-relief")->IsClassSet("is-active") &&
        document->GetElementById("surface-map-scale-title")->GetInnerRML() == "Surface shift since start" &&
        document->GetElementById("surface-map-minimum")->GetInnerRML() == "-0.000033 m" &&
        document->GetElementById("surface-map-maximum")->GetInnerRML() == "-0.000012 m" &&
        document->GetElementById("surface-map-here")->GetInnerRML() == "Here -0.000025 m" &&
        document->GetElementById("surface-map-range")->GetInnerRML() == "Span 0.000021 m" &&
        click("overlay-lid-load") && inspector.consumePendingOrbitalDiagnosticOverlayMode() == LidLoad;
    inspector.publishPlanetMap(true, LidLoad, legend, 0);
    const bool noLidLoad = document->GetElementById("surface-lid-load-heading")->GetInnerRML() == "No shared solid layer" &&
        !document->GetElementById("surface-lid-load-readings")->IsVisible(true);
    legend.lidLoad.minimum = 0.0;
    legend.lidLoad.maximum = 8e6;
    legend.lidLoad.values[0] = 4e6;
    legend.strongestLidLoads[0] = render::world::RegionalLidLoad{5U, 1.0, 4e6, 25.0};
    inspector.publishPlanetMap(true, LidLoad, legend, 0);
    context->Update();
    const bool lidLoadReadout = noLidLoad && document->GetElementById("overlay-lid-load")->IsClassSet("is-active") &&
        document->GetElementById("surface-lid-load-readings")->IsVisible(true) &&
        document->GetElementById("surface-map-here")->GetInnerRML() == "Here 4 MN/m" &&
        document->GetElementById("surface-lid-load-here")->GetInnerRML() == "Tension 4 MPa" &&
        document->GetElementById("surface-lid-load-neighbor")->GetInnerRML() == "Compression 4 MPa" &&
        document->GetElementById("surface-lid-load-energy")->GetInnerRML() == "25 J/m²" &&
        click("overlay-natural-surface") && inspector.consumePendingOrbitalDiagnosticOverlayMode() == NaturalSurface;
    inspector.publishPlanetMap(false, NaturalSurface, legend, 0);
    context->Update();
    const bool experimentVisible = click("surface-inspect-experiments");
    context->Update();
    const bool shearCardVisibility = shearHiddenOnSurfaceMap && shearHiddenOnThermalMap &&
        experimentVisible && shearCard->IsVisible(true);
    const bool planetSize = sizeAtImpact && sizeAfterCooling && smallSizeChange && !sizeCard->IsVisible(true);
    const bool passed = originReadout && !originCard->IsVisible(true) && planetSize && hotAndCold && tensionReadout && bondReadout && resetSelection && shearReadout && fractureReadout &&
        dropReadout && contractionReadout && propagationReadout && mapReadout && reliefReadout && lidLoadReadout && shearCardVisibility && longJump;
    std::printf("[surface-heating] Clicks and distinct surface readouts: %s "
        "(shear=%d fracture=%d ledge=%d shear card visibility=%d cooling relief=%d lid load=%d 100k jump=%d planet size=%d origin=%d)\n",
        passed ? "PASS" : "FAIL", shearReadout, fractureReadout, dropReadout, shearCardVisibility, reliefReadout, lidLoadReadout, longJump, planetSize, originReadout);
    return passed;
}

} // namespace derivean::application::test
