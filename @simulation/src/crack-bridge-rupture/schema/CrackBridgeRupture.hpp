#pragma once

#include "crack-bridge-rupture/schema/CrackBridgeRuptureEvent.hpp"

#include <optional>

namespace derivean::simulation::crackBridgeRupture {

struct CrackBridgeRupture {
    double bridgeForceNewtons;
    double intactForceNewtons;
    double additionalOpeningMeters;
    double actuatorWorkJoules;
    double elasticEnergyJoules;
    std::optional<CrackBridgeRuptureEvent> event;
};

} // namespace derivean::simulation::crackBridgeRupture
