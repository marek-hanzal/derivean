#include "elastic-sample-inspector/service/ElasticSampleControls.hpp"

#include "elastic-compression/fn/EvaluateAxialCompression.hpp"
#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFluidGap.hpp"
#include "elastic-sample-inspector/fn/SetElasticShearDrawing.hpp"
#include "flow-driven-shear-inspector/constant/FlowDrivenShearFixture.hpp"
#include "flow-driven-shear-inspector/fn/PublishFlowDrivenShear.hpp"
#include "pressure-driven-shear-inspector/constant/PressureDrivenShearFixture.hpp"
#include "pressure-driven-shear-inspector/fn/PublishPressureDrivenShear.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>
#include <cstdio>
#include <span>

namespace derivean::application::ui {

namespace {

constexpr const char* buttonIdentifiers[] = {"unload-sample", "apply-reference-load", "apply-double-load", "reverse-sample-flow"};
constexpr double buttonForcesNewtons[] = {0.0, elasticSampleReferenceForceNewtons, 2.0 * elasticSampleReferenceForceNewtons};
constexpr double buttonWallSpeedsMetersPerSecond[] = {
    0.0, flowShearReferenceSpeedMetersPerSecond, flowShearMaximumSpeedMetersPerSecond, -flowShearMaximumSpeedMetersPerSecond,
};
constexpr double buttonReservoirHeadMeters[] = {
    0.0, pressureShearReferenceHeadMeters, pressureShearMaximumHeadMeters, -pressureShearMaximumHeadMeters,
};

std::span<const double> settingValues(ElasticSampleMode mode) noexcept {
    switch (mode) {
        case ElasticSampleMode::PressureDrivenShear:
            return buttonReservoirHeadMeters;
        case ElasticSampleMode::FlowDrivenShear:
            return buttonWallSpeedsMetersPerSecond;
        default:
            return buttonForcesNewtons;
    }
}

void showResponse(Rml::ElementDocument& document, double stressPascals, double strain,
    double displacementMeters, double elasticEnergyJoules) {
    setDocumentElementNumber(document, "sample-stress", "%.2f MPa", stressPascals / 1e6);
    setDocumentElementNumber(document, "sample-strain", "%.2f µε", strain * 1e6);
    setDocumentElementNumber(document, "sample-displacement", "%.4f µm", displacementMeters * 1e6);
    setDocumentElementNumber(document, "sample-elastic-energy", "%.3f µJ", elasticEnergyJoules * 1e6);
}

bool showCompression(Rml::ElementDocument& document, Rml::Element& specimen, double lengthMeters, double forceNewtons) {
    constexpr double youngModulus = simulation::silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin;
    const auto response = simulation::elasticCompression::evaluateAxialCompression(
        {lengthMeters, elasticSampleCrossSectionSquareMeters, youngModulus, forceNewtons});
    if (!response) {
        return false;
    }

    showResponse(document, response->compressiveStressPascals, response->compressiveStrain,
        response->shorteningMeters, response->elasticEnergyJoules);
    setDocumentElementNumber(document, "sample-loaded-thickness", "%.5f mm", (lengthMeters - response->shorteningMeters) * 1e3);
    constexpr double referenceStrain = elasticSampleReferenceStressPascals / youngModulus;
    // The reference load shortens the drawing by 12% of its unloaded height so its effect is visible.
    constexpr double referenceDrawingShorteningPercent = 12.0;
    const double shorteningPercent = referenceDrawingShorteningPercent * response->compressiveStrain / referenceStrain;
    char topPosition[32];
    std::snprintf(topPosition, sizeof(topPosition), "%.6g%%", shorteningPercent);
    return specimen.SetProperty("top", topPosition);
}

bool showShear(Rml::ElementDocument& document, Rml::Element& specimen, double lengthMeters, double forceNewtons) {
    constexpr double shearModulus = simulation::silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin;
    const auto response = simulation::elasticShear::evaluateSimpleShear(
        {lengthMeters, elasticSampleCrossSectionSquareMeters, shearModulus, forceNewtons});
    if (!response) {
        return false;
    }

    showResponse(document, response->shearStressPascals, response->shearStrain,
        response->lateralDisplacementMeters, response->elasticEnergyJoules);
    constexpr double referenceStrain = elasticSampleReferenceStressPascals / shearModulus;
    return setElasticShearDrawing(document, specimen, response->shearStrain / referenceStrain);
}

} // namespace

ElasticSampleControls::ElasticSampleControls(
    Rml::ElementDocument& document, double unloadedLengthMeters, double gravityMetersPerSecondSquared, ElasticSampleMode mode
) noexcept : document_(document), unloadedLengthMeters_(unloadedLengthMeters),
    gravityMetersPerSecondSquared_(gravityMetersPerSecondSquared), mode_(mode) {}

ElasticSampleControls::~ElasticSampleControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ElasticSampleControls::attach() {
    using namespace simulation::silicateElasticity;
    const bool shear = mode_ != ElasticSampleMode::Compression;
    const bool pressureDriven = mode_ == ElasticSampleMode::PressureDrivenShear;
    const bool hasFluid = pressureDriven || mode_ == ElasticSampleMode::FlowDrivenShear;
    if (shear) {
        auto* inspector = document_.GetElementById("elastic-sample-inspector");
        if (inspector == nullptr) {
            return false;
        }
        inspector->SetClass("is-shear", true);
        setDocumentElementText(document_, "elastic-sample-title", "Elastic shear");
        setDocumentElementText(document_, "sample-setting-label", "Tangential load");
        setDocumentElementText(document_, "sample-modulus-label", "Shear modulus");
        setDocumentElementText(document_, "sample-stress-label", "Shear stress");
        setDocumentElementText(document_, "sample-strain-label", "Shear strain");
        setDocumentElementText(document_, "sample-displacement-label", "Lateral displacement");
        setDocumentElementText(document_, "sample-drawing-caption", "Exaggerated displacement · line marks unloaded edge");
        if (hasFluid) {
            inspector->SetClass("is-flow-driven", true);
            setDocumentElementNumber(document_, "sample-fluid-gap", "%.2f mm", elasticSampleFluidGapMeters * 1e3);
            setDocumentElementNumber(document_, "sample-fluid-viscosity", "%.2f Pa·s", elasticSampleFluidViscosityPascalSeconds);
            if (pressureDriven) {
                inspector->SetClass("is-pressure-driven", true);
                initializePressureDrivenShearReadings(document_, gravityMetersPerSecondSquared_);
            } else {
                initializeFlowDrivenShearReadings(document_);
            }
        }
    }
    setDocumentElementNumber(document_, "sample-age", "At %.0f min", elasticSampleAgeSeconds / 60.0);
    setDocumentElementNumber(document_, "sample-unloaded-thickness", "%.5f mm", unloadedLengthMeters_ * 1e3);
    setDocumentElementNumber(document_, "sample-cross-section", "%.2f cm²", elasticSampleCrossSectionSquareMeters * 1e4);
    const double modulus = shear ? forsteriteShearModulusPascalsAt1200Kelvin : forsteriteYoungModulusPascalsAt1200Kelvin;
    setDocumentElementNumber(document_, "sample-modulus", "%.2f GPa", modulus / 1e9);
    const auto settings = settingValues(mode_);
    const char* settingFormat = pressureDriven ? "%+.2f m" : (hasFluid ? "%+.0f cm/s" : "%.0f N");
    const double settingScale = mode_ == ElasticSampleMode::FlowDrivenShear ? 1e2 : 1.0;
    for (std::size_t index = 0; index < settings.size(); ++index) {
        auto* button = document_.GetElementById(buttonIdentifiers[index]);
        if (button == nullptr) {
            return false;
        }
        if (index != 0) {
            setDocumentElementNumber(document_, buttonIdentifiers[index], settingFormat, settings[index] * settingScale);
        }
        button->AddEventListener(Rml::EventId::Click, this);
        buttons_[index] = button;
    }
    return showSetting(0);
}

void ElasticSampleControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < settingValues(mode_).size(); ++index) {
        if (event.GetCurrentElement() == buttons_[index]) {
            if (!showSetting(index)) {
                std::fprintf(stderr, "[elastic-sample] Could not apply setting %zu.\n", index);
            }
            return;
        }
    }
}

bool ElasticSampleControls::showSetting(std::size_t selectedIndex) {
    auto* specimen = document_.GetElementById("sample-specimen");
    if (specimen == nullptr) {
        return false;
    }
    const auto settings = settingValues(mode_);
    const double setting = settings[selectedIndex];
    bool updated = false;
    switch (mode_) {
        case ElasticSampleMode::Compression:
            updated = showCompression(document_, *specimen, unloadedLengthMeters_, setting);
            break;
        case ElasticSampleMode::Shear:
            updated = showShear(document_, *specimen, unloadedLengthMeters_, setting);
            break;
        case ElasticSampleMode::FlowDrivenShear:
            updated = publishFlowDrivenShear(document_, *specimen, unloadedLengthMeters_, setting);
            break;
        case ElasticSampleMode::PressureDrivenShear:
            updated = publishPressureDrivenShear(document_, *specimen, unloadedLengthMeters_, gravityMetersPerSecondSquared_, setting);
            break;
    }
    if (!updated) {
        return false;
    }
    if (mode_ == ElasticSampleMode::Compression || mode_ == ElasticSampleMode::Shear) {
        setDocumentElementNumber(document_, "sample-setting-value", "%.0f N", setting);
    }
    for (std::size_t index = 0; index < settings.size(); ++index) {
        buttons_[index]->SetClass("is-active", index == selectedIndex);
    }
    return true;
}

} // namespace derivean::application::ui
