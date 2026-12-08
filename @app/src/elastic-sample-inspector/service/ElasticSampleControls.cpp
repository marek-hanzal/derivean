#include "elastic-sample-inspector/service/ElasticSampleControls.hpp"

#include "elastic-compression/fn/EvaluateAxialCompression.hpp"
#include "elastic-sample-inspector/constant/ElasticSampleFixture.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <RmlUi/Core/Event.h>
#include <cstdio>

namespace derivean::application::ui {

namespace {

constexpr const char* buttonIdentifiers[] = {"unload-sample", "apply-reference-load", "apply-double-load"};
constexpr double buttonForcesNewtons[] = {0.0, elasticSampleReferenceForceNewtons, 2.0 * elasticSampleReferenceForceNewtons};

// Presentation only. At the reference stress each shortening occupies 12% of the unloaded drawing.
constexpr double referenceDrawingShorteningPercent = 12.0;

void setReading(Rml::ElementDocument& document, const char* identifier, const char* format, double value) {
    char text[64];
    std::snprintf(text, sizeof(text), format, value);
    setDocumentElementText(document, identifier, text);
}

} // namespace

ElasticSampleControls::ElasticSampleControls(Rml::ElementDocument& document, double unloadedLengthMeters) noexcept
    : document_(document), input_{
        .unloadedLengthMeters = unloadedLengthMeters,
        .crossSectionSquareMeters = elasticSampleCrossSectionSquareMeters,
        .youngModulusPascals = simulation::silicateElasticity::forsteriteYoungModulusPascalsAt1200Kelvin,
        .compressiveForceNewtons = 0.0,
    } {}

ElasticSampleControls::~ElasticSampleControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ElasticSampleControls::attach() {
    setReading(document_, "sample-age", "At %.0f min", elasticSampleAgeSeconds / 60.0);
    setReading(document_, "sample-unloaded-thickness", "%.5f mm", input_.unloadedLengthMeters * 1e3);
    setReading(document_, "sample-cross-section", "%.2f cm²", input_.crossSectionSquareMeters * 1e4);
    setReading(document_, "sample-young-modulus", "%.2f GPa", input_.youngModulusPascals / 1e9);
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
    auto input = input_;
    input.compressiveForceNewtons = forceNewtons;
    const auto response = simulation::elasticCompression::evaluateAxialCompression(input);
    auto* specimen = document_.GetElementById("sample-specimen");
    if (!response || specimen == nullptr) {
        return false;
    }

    setReading(document_, "sample-force", "%.0f N", forceNewtons);
    setReading(document_, "sample-compressive-stress", "%.2f MPa", response->compressiveStressPascals / 1e6);
    setReading(document_, "sample-compressive-strain", "%.2f µε", response->compressiveStrain * 1e6);
    setReading(document_, "sample-shortening", "%.4f µm", response->shorteningMeters * 1e6);
    setReading(document_, "sample-loaded-thickness", "%.5f mm",
        (input.unloadedLengthMeters - response->shorteningMeters) * 1e3);
    setReading(document_, "sample-elastic-energy", "%.3f µJ", response->elasticEnergyJoules * 1e6);
    const double referenceStrain = elasticSampleReferenceStressPascals / input.youngModulusPascals;
    const double shorteningPercent = referenceDrawingShorteningPercent * response->compressiveStrain / referenceStrain;
    char topPosition[32];
    std::snprintf(topPosition, sizeof(topPosition), "%.6g%%", shorteningPercent);
    specimen->SetProperty("top", topPosition);
    for (std::size_t index = 0; index < buttons_.size(); ++index) {
        buttons_[index]->SetClass("is-active", forceNewtons == buttonForcesNewtons[index]);
    }
    return true;
}

} // namespace derivean::application::ui
