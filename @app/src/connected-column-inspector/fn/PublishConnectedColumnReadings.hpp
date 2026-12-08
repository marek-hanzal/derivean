#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnReadings.hpp"
#include "connected-liquid-columns/schema/ConnectedLiquidColumnState.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishConnectedColumnReadings(Rml::ElementDocument& document,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings& current,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings& initial,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnState& state, double elapsedSeconds);

} // namespace derivean::application::ui
