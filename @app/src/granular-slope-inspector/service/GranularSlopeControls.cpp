#include "granular-slope-inspector/service/GranularSlopeControls.hpp"

#include "granular-slope-inspector/constant/GranularSlopeFixture.hpp"
#include "granular-slope-inspector/fn/PublishGranularSlopeReadings.hpp"
#include "granular-slope/fn/MeasureGranularSlope.hpp"
#include "granular-slope/fn/RelaxGranularSlope.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

namespace {

constexpr char resetIdentifier[] = "reset-granular-slope";
constexpr char mildIdentifier[] = "select-mild-granular-slope";
constexpr char steepIdentifier[] = "select-steep-granular-slope";
constexpr char relaxIdentifier[] = "relax-granular-slope";

} // namespace

GranularSlopeControls::GranularSlopeControls(Rml::ElementDocument& document) noexcept : document_(document) {}

GranularSlopeControls::~GranularSlopeControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool GranularSlopeControls::attach() {
    using namespace simulation::granularMaterial;
    constexpr std::array identifiers{resetIdentifier, mildIdentifier, steepIdentifier, relaxIdentifier};
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }

    setDocumentElementNumber(document_, "granular-slope-start-angle", "%.1f°", aquariumSandStartAngleDegrees);
    setDocumentElementNumber(document_, "granular-slope-stop-angle", "%.1f°", aquariumSandStopAngleDegrees);
    setDocumentElementNumber(document_, "granular-slope-density", "%.0f kg/m³", referenceAquariumSand.bulkDensityKilogramsPerCubicMeter);
    setDocumentElementNumber(document_, "granular-slope-grain-size", "%.2f mm", aquariumSandMeanGrainDiameterMeters * 1000.0);
    setDocumentElementNumber(document_, "granular-slope-pitch", "%.0f mm", granularSlopeFixtureGeometry.centerSpacingMeters * 1000.0);
    setDocumentElementNumber(document_, "granular-slope-gravity", "%.2f m/s²", granularSlopeFixtureGeometry.gravityMetersPerSecondSquared);
    return prepare(false);
}

bool GranularSlopeControls::prepare(bool steep) {
    const auto start = initialGranularSlope(steep);
    const auto readings = simulation::granularSlope::measureGranularSlope(
        granularSlopeFixtureGeometry, simulation::granularMaterial::referenceAquariumSand, start);
    if (!readings || !publishGranularSlopeReadings(document_, *readings, *readings, start, 0.0)) {
        return false;
    }
    state_ = start;
    initial_ = *readings;
    initialLeftMassKilograms_ = start.leftMassKilograms;
    steep_ = steep;
    document_.GetElementById(steepIdentifier)->SetClass("is-active", steep);
    document_.GetElementById(mildIdentifier)->SetClass("is-active", !steep);
    setDocumentElementText(document_, "granular-slope-phase", "Ready");
    return true;
}

bool GranularSlopeControls::relax() {
    using namespace simulation::granularSlope;
    const auto& material = simulation::granularMaterial::referenceAquariumSand;
    const auto next = relaxGranularSlope(granularSlopeFixtureGeometry, material, state_);
    if (!next) {
        return false;
    }
    const auto readings = measureGranularSlope(granularSlopeFixtureGeometry, material, *next);
    const double transferredMass = initialLeftMassKilograms_ - next->leftMassKilograms;
    if (!readings || !publishGranularSlopeReadings(document_, *readings, initial_, *next, transferredMass)) {
        return false;
    }
    state_ = *next;
    setDocumentElementText(document_, "granular-slope-phase", transferredMass == 0.0 ? "Stable" : "Settled");
    return true;
}

void GranularSlopeControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    bool updated = false;
    if (identifier == resetIdentifier) {
        updated = prepare(steep_);
    } else if (identifier == mildIdentifier || identifier == steepIdentifier) {
        updated = prepare(identifier == steepIdentifier);
    } else if (identifier == relaxIdentifier) {
        updated = relax();
    }
    setDocumentElementText(document_, "granular-slope-status", updated ? "" : "Step failed");
}

} // namespace derivean::application::ui
