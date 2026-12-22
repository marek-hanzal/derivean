#pragma once

#include "crustal-impacts/schema/InteriorCraterFloodConstraint.hpp"

namespace derivean::simulation::crustalImpacts {

// Evaluated single-crater profile at local tangent-plane displacement (downrangeMeters, crossrangeMeters).
struct CraterProfileEvaluation {
    double elevationDeltaMeters = 0.0;
    double radialSlopeMetersPerMeter = 0.0;
    double downrangeSlopeMetersPerMeter = 0.0;
    double crossrangeSlopeMetersPerMeter = 0.0;
    double excavationDepthMeters = 0.0;
    double exposedOpticalExcavationDepthMeters = 0.0;
    InteriorCraterFloodConstraint interiorFlood{};
    double ejectaThicknessMeters = 0.0;
    double brecciaDamageBoost = 0.0;
    double wallTalusFraction = 0.0;
    double ejectaRayIntensity = 0.0;
    double boulderCoverage = 0.0;
};

} // namespace derivean::simulation::crustalImpacts
