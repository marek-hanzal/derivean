#include "granular-pile-inspector/service/GranularPileControls.hpp"

#include "granular-pile-inspector/constant/GranularPileFixture.hpp"
#include "granular-pile-inspector/fn/PublishGranularPileReadings.hpp"
#include "granular-pile/fn/RelaxGranularPile.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

namespace {

constexpr char resetIdentifier[] = "reset-granular-pile";
constexpr char mildIdentifier[] = "select-mild-granular-pile";
constexpr char steepIdentifier[] = "select-steep-granular-pile";
constexpr char relaxIdentifier[] = "relax-granular-pile";

} // namespace

GranularPileControls::GranularPileControls(Rml::ElementDocument& document) noexcept : document_(document) {}

GranularPileControls::~GranularPileControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool GranularPileControls::attach() {
    constexpr std::array identifiers{resetIdentifier, mildIdentifier, steepIdentifier, relaxIdentifier};
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        buttons_[index]->AddEventListener(Rml::EventId::Click, this);
    }
    using namespace simulation::granularMaterial;
    setDocumentElementNumber(document_, "granular-pile-start-angle", "%.1f°", aquariumSandStartAngleDegrees);
    setDocumentElementNumber(document_, "granular-pile-stop-angle", "%.1f°", aquariumSandStopAngleDegrees);
    setDocumentElementNumber(document_, "granular-pile-pitch", "%.0f mm", granularSlopeFixtureGeometry.centerSpacingMeters * 1000.0);
    return prepare(false);
}

bool GranularPileControls::prepare(bool steep) {
    const auto start = initialGranularPile(steep);
    if (!publishGranularPileReadings(document_, start, start)) {
        return false;
    }
    state_ = initial_ = start;
    steep_ = steep;
    document_.GetElementById(steepIdentifier)->SetClass("is-active", steep);
    document_.GetElementById(mildIdentifier)->SetClass("is-active", !steep);
    setDocumentElementText(document_, "granular-pile-phase", "Ready");
    return true;
}

bool GranularPileControls::relax() {
    const auto next = simulation::granularPile::relaxGranularPile(
        granularSlopeFixtureGeometry, simulation::granularMaterial::referenceAquariumSand, state_);
    if (!next || !publishGranularPileReadings(document_, *next, initial_)) {
        return false;
    }
    state_ = *next;
    const bool moved = state_.centerMassKilograms != initial_.centerMassKilograms;
    setDocumentElementText(document_, "granular-pile-phase", moved ? "Settled" : "Stable");
    return true;
}

void GranularPileControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    bool updated = false;
    if (identifier == resetIdentifier) {
        updated = prepare(steep_);
    } else if (identifier == mildIdentifier || identifier == steepIdentifier) {
        updated = prepare(identifier == steepIdentifier);
    } else if (identifier == relaxIdentifier) {
        updated = relax();
    }
    setDocumentElementText(document_, "granular-pile-status", updated ? "" : "Step failed");
}

} // namespace derivean::application::ui
