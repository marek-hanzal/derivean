#include "elastic-sample-inspector/service/ElasticSampleControls.hpp"

#include "elastic-compression/fn/EvaluateAxialCompression.hpp"
#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/Event.h>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::ui {

namespace {

constexpr const char* buttonIdentifiers[] = {"unload-sample", "apply-reference-load", "apply-double-load"};
constexpr double buttonForcesNewtons[] = {0.0, elasticSampleReferenceForceNewtons, 2.0 * elasticSampleReferenceForceNewtons};

// At the reference stress the exaggerated displacement occupies 12% of the drawing's unloaded height.
constexpr double referenceDrawingDisplacementFraction = 0.12;

void setReading(Rml::ElementDocument& document, const char* identifier, const char* format, double value) {
    char text[64];
    std::snprintf(text, sizeof(text), format, value);
    setDocumentElementText(document, identifier, text);
}

void showResponse(Rml::ElementDocument& document, double stressPascals, double strain,
    double displacementMeters, double elasticEnergyJoules) {
    setReading(document, "sample-stress", "%.2f MPa", stressPascals / 1e6);
    setReading(document, "sample-strain", "%.2f µε", strain * 1e6);
    setReading(document, "sample-displacement", "%.4f µm", displacementMeters * 1e6);
    setReading(document, "sample-elastic-energy", "%.3f µJ", elasticEnergyJoules * 1e6);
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
    setReading(document, "sample-loaded-thickness", "%.5f mm", (lengthMeters - response->shorteningMeters) * 1e3);
    constexpr double referenceStrain = elasticSampleReferenceStressPascals / youngModulus;
    const double shorteningPercent = 100.0 * referenceDrawingDisplacementFraction * response->compressiveStrain / referenceStrain;
    char topPosition[32];
    std::snprintf(topPosition, sizeof(topPosition), "%.6g%%", shorteningPercent);
    return specimen.SetProperty("top", topPosition);
}

bool showShear(Rml::ElementDocument& document, Rml::Element& specimen, double lengthMeters, double forceNewtons) {
    constexpr double shearModulus = simulation::silicateElasticity::forsteriteShearModulusPascalsAt1200Kelvin;
    const auto response = simulation::elasticShear::evaluateSimpleShear(
        {lengthMeters, elasticSampleCrossSectionSquareMeters, shearModulus, forceNewtons});
    auto* upperPlaten = document.GetElementById("sample-upper-platen");
    if (!response || upperPlaten == nullptr) {
        return false;
    }

    showResponse(document, response->shearStressPascals, response->shearStrain,
        response->lateralDisplacementMeters, response->elasticEnergyJoules);
    constexpr double referenceStrain = elasticSampleReferenceStressPascals / shearModulus;
    const double displayedStrain = referenceDrawingDisplacementFraction * response->shearStrain / referenceStrain;
    const double angleDegrees = std::atan(displayedStrain) * 180.0 / std::numbers::pi;
    char specimenTransform[32];
    char platenTransform[32];
    // The sample skews around the fixed bottom. The inverse skew keeps the top platen rigid as it slides.
    std::snprintf(specimenTransform, sizeof(specimenTransform), "skewX(%.7fdeg)", -angleDegrees);
    std::snprintf(platenTransform, sizeof(platenTransform), "skewX(%.7fdeg)", angleDegrees);
    return specimen.SetProperty("transform", specimenTransform) && upperPlaten->SetProperty("transform", platenTransform);
}

} // namespace

ElasticSampleControls::ElasticSampleControls(
    Rml::ElementDocument& document, double unloadedLengthMeters, ElasticSampleMode mode
) noexcept : document_(document), unloadedLengthMeters_(unloadedLengthMeters), mode_(mode) {}

ElasticSampleControls::~ElasticSampleControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ElasticSampleControls::attach() {
    using namespace simulation::silicateElasticity;
    const bool shear = mode_ == ElasticSampleMode::Shear;
    if (shear) {
        auto* inspector = document_.GetElementById("elastic-sample-inspector");
        if (inspector == nullptr) {
            return false;
        }
        inspector->SetClass("is-shear", true);
        setDocumentElementText(document_, "elastic-sample-title", "Elastic shear");
        setDocumentElementText(document_, "sample-force-label", "Tangential load");
        setDocumentElementText(document_, "sample-modulus-label", "Shear modulus");
        setDocumentElementText(document_, "sample-stress-label", "Shear stress");
        setDocumentElementText(document_, "sample-strain-label", "Shear strain");
        setDocumentElementText(document_, "sample-displacement-label", "Lateral displacement");
        setDocumentElementText(document_, "sample-drawing-caption", "Exaggerated displacement · line marks unloaded edge");
    }
    setReading(document_, "sample-age", "At %.0f min", elasticSampleAgeSeconds / 60.0);
    setReading(document_, "sample-unloaded-thickness", "%.5f mm", unloadedLengthMeters_ * 1e3);
    setReading(document_, "sample-cross-section", "%.2f cm²", elasticSampleCrossSectionSquareMeters * 1e4);
    const double modulus = shear ? forsteriteShearModulusPascalsAt1200Kelvin : forsteriteYoungModulusPascalsAt1200Kelvin;
    setReading(document_, "sample-modulus", "%.2f GPa", modulus / 1e9);
    setReading(document_, buttonIdentifiers[1], "%.0f N", buttonForcesNewtons[1]);
    setReading(document_, buttonIdentifiers[2], "%.0f N", buttonForcesNewtons[2]);
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        auto* button = document_.GetElementById(buttonIdentifiers[index]);
        if (button == nullptr) {
            return false;
        }
        button->AddEventListener(Rml::EventId::Click, this);
        buttons_[index] = button;
    }
    return showLoad(0.0);
}

void ElasticSampleControls::ProcessEvent(Rml::Event& event) {
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        if (event.GetCurrentElement() == buttons_[index]) {
            if (!showLoad(buttonForcesNewtons[index])) {
                std::fprintf(stderr, "[elastic-sample] Could not update the specimen at %.17g N.\n", buttonForcesNewtons[index]);
            }
            return;
        }
    }
}

bool ElasticSampleControls::showLoad(double forceNewtons) {
    auto* specimen = document_.GetElementById("sample-specimen");
    if (specimen == nullptr) {
        return false;
    }
    const bool updated = mode_ == ElasticSampleMode::Shear ?
        showShear(document_, *specimen, unloadedLengthMeters_, forceNewtons) :
        showCompression(document_, *specimen, unloadedLengthMeters_, forceNewtons);
    if (!updated) {
        return false;
    }
    setReading(document_, "sample-force", "%.0f N", forceNewtons);
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        buttons_[index]->SetClass("is-active", forceNewtons == buttonForcesNewtons[index]);
    }
    return true;
}

} // namespace derivean::application::ui
