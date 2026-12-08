#include "connected-column-inspector/service/ConnectedColumnControls.hpp"

#include "connected-column-inspector/constant/ConnectedColumnFixture.hpp"
#include "connected-column-inspector/fn/PublishConnectedColumnReadings.hpp"
#include "connected-liquid-columns/fn/AdvanceConnectedLiquidColumns.hpp"
#include "connected-liquid-columns/fn/MeasureConnectedLiquidColumns.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

#include <RmlUi/Core/Event.h>

namespace derivean::application::ui {

namespace {

constexpr char resetIdentifier[] = "reset-connected-columns";
constexpr char oneMinuteIdentifier[] = "advance-columns-one-minute";
constexpr char fiveMinutesIdentifier[] = "advance-columns-five-minutes";
constexpr char oneHourIdentifier[] = "advance-columns-one-hour";
constexpr char unequalStartIdentifier[] = "start-unequal-columns";
constexpr char equalStartIdentifier[] = "start-equal-columns";
constexpr double secondsPerMinute = 60.0;
constexpr double secondsPerHour = 60.0 * secondsPerMinute;

} // namespace

ConnectedColumnControls::ConnectedColumnControls(Rml::ElementDocument& document, double gravityMetersPerSecondSquared) noexcept
    : document_(document), geometry_(connectedColumnGeometry(gravityMetersPerSecondSquared)) {}

ConnectedColumnControls::~ConnectedColumnControls() {
    for (auto* button : buttons_) {
        if (button != nullptr) {
            button->RemoveEventListener(Rml::EventId::Click, this);
        }
    }
}

bool ConnectedColumnControls::attach() {
    constexpr std::array identifiers{
        resetIdentifier, oneMinuteIdentifier, fiveMinutesIdentifier, oneHourIdentifier, unequalStartIdentifier, equalStartIdentifier,
    };
    static_assert(identifiers.size() == std::tuple_size_v<decltype(buttons_)>);
    for (std::size_t index = 0; index < identifiers.size(); ++index) {
        auto* button = document_.GetElementById(identifiers[index]);
        if (button == nullptr) {
            return false;
        }
        buttons_[index] = button;
        button->AddEventListener(Rml::EventId::Click, this);
    }

    setDocumentElementNumber(document_, "column-gravity", "%.2f m/s²", geometry_.gravityMetersPerSecondSquared);
    setDocumentElementNumber(document_, "column-passage-height", "%.2f mm", geometry_.passageTopMeters * 1000.0);
    setDocumentElementNumber(document_, "column-passage-viscosity", "%.1f Pa·s", geometry_.passageDynamicViscosityPascalSeconds);
    return reset(false);
}

bool ConnectedColumnControls::reset(bool equalLevels) {
    const auto start = initialConnectedColumnState(equalLevels);
    const auto reading = simulation::connectedLiquidColumns::measureConnectedLiquidColumns(geometry_, start);
    if (!reading) {
        return false;
    }
    state_ = start;
    initial_ = *reading;
    elapsedSeconds_ = 0.0;
    equalLevels_ = equalLevels;
    document_.GetElementById(equalStartIdentifier)->SetClass("is-active", equalLevels);
    document_.GetElementById(unequalStartIdentifier)->SetClass("is-active", !equalLevels);
    publishConnectedColumnReadings(document_, *reading, initial_, state_, elapsedSeconds_);
    return true;
}

bool ConnectedColumnControls::advance(double stepSeconds) {
    using namespace simulation::connectedLiquidColumns;
    const auto next = advanceConnectedLiquidColumns(geometry_, state_, stepSeconds);
    if (!next) {
        return false;
    }
    const auto reading = measureConnectedLiquidColumns(geometry_, *next);
    if (!reading) {
        return false;
    }
    state_ = *next;
    elapsedSeconds_ += stepSeconds;
    publishConnectedColumnReadings(document_, *reading, initial_, state_, elapsedSeconds_);
    return true;
}

void ConnectedColumnControls::ProcessEvent(Rml::Event& event) {
    const auto& identifier = event.GetCurrentElement()->GetId();
    bool updated = false;
    if (identifier == resetIdentifier) {
        updated = reset(equalLevels_);
    } else if (identifier == oneMinuteIdentifier) {
        updated = advance(secondsPerMinute);
    } else if (identifier == fiveMinutesIdentifier) {
        updated = advance(5.0 * secondsPerMinute);
    } else if (identifier == oneHourIdentifier) {
        updated = advance(secondsPerHour);
    } else if (identifier == unequalStartIdentifier || identifier == equalStartIdentifier) {
        updated = reset(identifier == equalStartIdentifier);
    }
    setDocumentElementText(document_, "connected-column-status", updated ? "" : "Step failed");
}

} // namespace derivean::application::ui
