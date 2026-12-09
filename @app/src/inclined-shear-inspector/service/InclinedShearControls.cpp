#include "inclined-shear-inspector/service/InclinedShearControls.hpp"

#include "elastic-sample-inspector/fn/SetElasticShearDrawing.hpp"
#include "elastoplastic-shear/fn/MeasureElastoplasticShear.hpp"
#include "inclined-shear-inspector/constant/InclinedShearFixture.hpp"
#include "inclined-shear-inspector/fn/PublishInclinedShearReadings.hpp"
#include "inclined-shear-release/fn/CatchInclinedShearLoad.hpp"
#include "inclined-shear-release/fn/EvaluateInclinedShearRelease.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::ui {

namespace {

constexpr char resetIdentifier[] = "reset-inclined-shear";
constexpr char lightIdentifier[] = "select-inclined-light-load";
constexpr char heavyIdentifier[] = "select-inclined-heavy-load";
constexpr char releaseIdentifier[] = "release-inclined-load";
constexpr char catchIdentifier[] = "catch-inclined-load";

} // namespace

InclinedShearControls::InclinedShearControls(Rml::ElementDocument& document,
    simulation::elastoplasticShear::ElastoplasticShearSample layer, double gravityMetersPerSecondSquared) noexcept
    : document_(document), configuration_{layer, 0.0, gravityMetersPerSecondSquared, inclinedShearSlopeRadians} {}

InclinedShearControls::~InclinedShearControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool InclinedShearControls::attach() {
    specimen_ = document_.GetElementById("sample-specimen");
    auto* drawing = document_.GetElementById("inclined-shear-drawing");
    if (specimen_ == nullptr || drawing == nullptr || document_.GetElementById("inclined-shear-loading-mass") == nullptr) {
        return false;
    }
    const double slopeDegrees = configuration_.slopeRadians * (180.0 / std::numbers::pi);
    char rotation[32];
    std::snprintf(rotation, sizeof(rotation), "rotate(%.5fdeg)", slopeDegrees);
    if (!drawing->SetProperty("transform", rotation)) {
        return false;
    }

    constexpr std::array identifiers{resetIdentifier, lightIdentifier, heavyIdentifier, releaseIdentifier, catchIdentifier};
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }
    setDocumentElementNumber(document_, "inclined-shear-slope", "%.0f°", slopeDegrees);
    setDocumentElementNumber(document_, "inclined-shear-gravity", "%.2f m/s²", configuration_.gravityMetersPerSecondSquared);
    const double yieldForce = configuration_.layer.loadedAreaSquareMeters * configuration_.layer.shearYieldStressPascals;
    setDocumentElementNumber(document_, "inclined-shear-yield-force", "%.3f kN", yieldForce / 1000.0);
    setDocumentElementNumber(document_, lightIdentifier, "%.2g × yield", inclinedShearLightLoadFraction);
    setDocumentElementNumber(document_, heavyIdentifier, "%.2g × yield", inclinedShearHeavyLoadFraction);
    return prepare(false);
}

bool InclinedShearControls::prepare(bool heavyLoad) {
    const double fraction = heavyLoad ? inclinedShearHeavyLoadFraction : inclinedShearLightLoadFraction;
    const double yieldForce = configuration_.layer.loadedAreaSquareMeters * configuration_.layer.shearYieldStressPascals;
    auto configuration = configuration_;
    configuration.massKilograms = (fraction * yieldForce) /
        (configuration.gravityMetersPerSecondSquared * std::sin(configuration.slopeRadians));
    const auto initial = simulation::inclinedShearRelease::evaluateInclinedShearRelease(configuration, 0.0);
    if (!initial || !show(*initial)) {
        return false;
    }
    configuration_ = configuration;
    heavyLoad_ = heavyLoad;
    document_.GetElementById(heavyIdentifier)->SetClass("is-active", heavyLoad);
    document_.GetElementById(lightIdentifier)->SetClass("is-active", !heavyLoad);
    document_.GetElementById(releaseIdentifier)->RemoveAttribute("disabled");
    document_.GetElementById(catchIdentifier)->SetAttribute("disabled", true);
    setDocumentElementNumber(document_, "inclined-shear-mass", "%.1f kg", configuration_.massKilograms);
    document_.GetElementById("inclined-shear-loading-mass")->SetClass("is-removed", false);
    setDocumentElementText(document_, "inclined-shear-phase", "Held");
    return true;
}

bool InclinedShearControls::release() {
    const auto released = simulation::inclinedShearRelease::evaluateInclinedShearRelease(
        configuration_, response_.elasticQuarterPeriodSeconds);
    if (!released || !show(*released)) {
        return false;
    }
    document_.GetElementById(releaseIdentifier)->SetAttribute("disabled", true);
    document_.GetElementById(catchIdentifier)->RemoveAttribute("disabled");
    setDocumentElementText(document_, "inclined-shear-phase", "Moving");
    return true;
}

bool InclinedShearControls::catchAndUnload() {
    const auto caught = simulation::inclinedShearRelease::catchInclinedShearLoad(configuration_, response_);
    if (!caught || !show(*caught)) {
        return false;
    }
    document_.GetElementById(catchIdentifier)->SetAttribute("disabled", true);
    document_.GetElementById("inclined-shear-loading-mass")->SetClass("is-removed", true);
    setDocumentElementText(document_, "inclined-shear-phase", "Unloaded");
    return true;
}

bool InclinedShearControls::show(simulation::inclinedShearRelease::InclinedShearResponse response) {
    const auto layer = simulation::elastoplasticShear::measureElastoplasticShear(configuration_.layer, response.layer);
    if (!layer || !setElasticShearDrawing(document_, *specimen_, layer->totalDisplacementMeters / layer->yieldDisplacementMeters)) {
        return false;
    }
    response_ = response;
    publishInclinedShearReadings(document_, response_, *layer);
    return true;
}

void InclinedShearControls::ProcessEvent(Rml::Event& event) {
    auto* element = event.GetCurrentElement();
    if (element->HasAttribute("disabled")) {
        return;
    }
    const auto& identifier = element->GetId();
    bool updated = false;
    if (identifier == resetIdentifier) {
        updated = prepare(heavyLoad_);
    } else if (identifier == lightIdentifier || identifier == heavyIdentifier) {
        updated = prepare(identifier == heavyIdentifier);
    } else if (identifier == releaseIdentifier) {
        updated = release();
    } else if (identifier == catchIdentifier) {
        updated = catchAndUnload();
    }
    setDocumentElementText(document_, "inclined-shear-status", updated ? "" : "Step failed");
}

} // namespace derivean::application::ui
