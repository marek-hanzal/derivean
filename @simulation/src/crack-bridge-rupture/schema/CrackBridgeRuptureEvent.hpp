#pragma once

namespace derivean::simulation::crackBridgeRupture {

struct CrackBridgeRuptureEvent {
    double endDisplacementMeters;
    double bridgeForceBeforeNewtons;
    double intactForceBeforeNewtons;
    double intactForceIncreaseNewtons;
    double additionalOpeningBeforeMeters;
    double openingIncreaseMeters;
    double separationWorkJoules;
    double excessReleaseJoules;
};

} // namespace derivean::simulation::crackBridgeRupture
