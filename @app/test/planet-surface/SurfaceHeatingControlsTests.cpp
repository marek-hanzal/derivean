#include "GpuContractTests.hpp"

#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-drop/fn/AdvanceSurfaceDropTrial.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Box.h>
#include <RmlUi/Core/Core.h>

namespace derivean::application::test {

bool verifySurfaceHeatingControls(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::postImpact;
    constexpr float pixelDensity = 2.0f;
    ui::DiagnosticHud inspector;
    if (!inspector.initialize(graphicsDevice, 2880U, 1800U, pixelDensity, "ui/planet-surface.rml") ||
        !inspector.initializeSurfaceHeatingControls() || !inspector.initializeSurfaceShearControls() ||
        !inspector.initializeSurfaceDropControls()) return false;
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
    inspector.publishSurfaceHeating(*cooling);
    const bool hotAndCold = document->GetElementById("surface-center-temperature")->GetInnerRML() !=
        document->GetElementById("surface-side-temperature")->GetInnerRML();
    const auto* freeTension = document->GetElementById("center-lid-free-tension");
    const auto* heldTension = document->GetElementById("center-lid-held-tension");
    const bool tensionReadout = freeTension && heldTension && !freeTension->GetInnerRML().empty() &&
        !heldTension->GetInnerRML().empty() && freeTension->GetInnerRML() != heldTension->GetInnerRML();
    const auto* bondState = document->GetElementById("center-bond-state");
    const auto* bondFractureWork = document->GetElementById("center-bond-surface");
    const auto* bondElasticBefore = document->GetElementById("center-bond-before");
    const auto* bondElasticAfter = document->GetElementById("center-bond-after");
    const auto* bondReleased = document->GetElementById("center-bond-release");
    const bool bondReadout = bondState && bondFractureWork && bondElasticBefore && bondElasticAfter && bondReleased &&
        bondState->GetInnerRML().starts_with("Broken at ") && bondFractureWork->GetInnerRML().starts_with("19.") &&
        bondFractureWork->GetInnerRML() == bondElasticBefore->GetInnerRML() &&
        bondElasticAfter->GetInnerRML() == "0.000 mJ" && bondReleased->GetInnerRML() == "0.000 mJ";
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
    inspector.publishSurfaceDrop({});
    const auto* releaseButton = document->GetElementById("release-surface-ledge");
    const bool ledgeUnavailable = releaseButton && releaseButton->HasAttribute("disabled");
    SurfaceDropTrial drop{cooling->patch.centerLidBond.fractureAgeSeconds};
    inspector.publishSurfaceDrop(drop);
    const bool releasesLedge = click("release-surface-ledge") && inspector.takeSurfaceDropRunRequest() &&
        !inspector.takeSurfaceDropRunRequest();
    startSurfaceDropTrial(drop, 8.0);
    const bool dropAdvances = advanceSurfaceDropTrial(drop, 1.0, 8.0);
    inspector.publishSurfaceDrop(drop);
    const bool dropReadout = ledgeUnavailable && releasesLedge && dropAdvances &&
        document->GetElementById("surface-drop-state")->GetInnerRML() == "Landed" &&
        document->GetElementById("surface-drop-layers")->GetInnerRML() == "1 (6.25 cm)" &&
        document->GetElementById("surface-drop-heat")->GetInnerRML().starts_with("2.20");
    const bool passed = hotAndCold && tensionReadout && bondReadout && resetSelection && shearReadout && fractureReadout && dropReadout;
    std::printf("[surface-heating] Clicks and distinct surface readouts: %s (shear=%d fracture=%d ledge=%d)\n",
        passed ? "PASS" : "FAIL", shearReadout, fractureReadout, dropReadout);
    return passed;
}

} // namespace derivean::application::test
