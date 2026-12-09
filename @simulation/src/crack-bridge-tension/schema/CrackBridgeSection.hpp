#pragma once

namespace derivean::simulation::crackBridgeTension {

struct CrackBridgeSection {
    double stiffnessNewtonsPerMeter;
    double forceLimitNewtons;
    double openingLimitMeters;
};

} // namespace derivean::simulation::crackBridgeTension
