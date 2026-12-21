#pragma once

namespace derivean::simulation::crustalImpacts {

// Evaluated continuous physical impact crater contribution at a single point on the unit sphere.
struct ImpactCraterSample {
    double elevationDeltaMeters = 0.0;
    double tangentGradientX = 0.0;
    double tangentGradientY = 0.0;
    double tangentGradientZ = 0.0;
    double excavationDepthMeters = 0.0;
    double exposedOpticalExcavationDepthMeters = 0.0;
    double ejectaThicknessMeters = 0.0;
    double excavatedEjectaStrataDepthMeters = 0.0;
    double brecciaDamageBoost = 0.0;
    double wallTalusFraction = 0.0;
    double ejectaRayIntensity = 0.0;
    double boulderCoverage = 0.0;
    double regolithRoughnessVariation = 0.0;
};

} // namespace derivean::simulation::crustalImpacts
