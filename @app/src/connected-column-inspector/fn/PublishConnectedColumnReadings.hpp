#pragma once

#include "connected-liquid-columns/schema/ConnectedLiquidColumnReadings.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishConnectedColumnReadings(Rml::ElementDocument& document,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings& current,
    const simulation::connectedLiquidColumns::ConnectedLiquidColumnReadings& initial,
    double leftToRightFlowCubicMetersPerSecond, double elapsedSeconds);

} // namespace derivean::application::ui
