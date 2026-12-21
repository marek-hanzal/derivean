#pragma once

namespace derivean::simulation::crustalImpacts {

// Interior basin fluid-fill constraint of a single flooded macro crater at a point inside its bowl.
struct InteriorCraterFloodConstraint {
    double interiorFloodWeight = 0.0;
    double floodHeadAboveUnburiedMeters = 0.0;
    double shorelineFilletMeters = 0.0;
    double craterBurialDepthMeters = 0.0;
};

} // namespace derivean::simulation::crustalImpacts
