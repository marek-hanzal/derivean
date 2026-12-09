#pragma once

namespace derivean::simulation::crackBridgeTension {

struct CrackBridgeTension {
    bool reachedTensileLimit = false;
    double testedEndDisplacementMeters = 0.0;
    double bridgeForceNewtons = 0.0;
    double peakBridgeStressPascals = 0.0;
    double bridgeExtensionMeters = 0.0;
    double externalWorkJoules = 0.0;
    double elasticEnergyJoules = 0.0;
};

} // namespace derivean::simulation::crackBridgeTension
