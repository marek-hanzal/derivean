#pragma once

namespace derivean::engine::mesoscaleIncision {

// Per-node seepage-face outflow and basal sapping erodibility feedback where topography intersects a saturated
// permeable horizon resting on a low-permeability base.
struct SeepageFaceDischarge {
    double dischargeCubicMetersPerSecond = 0.0;
    double outcropFaceFraction = 0.0;
    double sappingErodibilityMultiplier = 1.0;
    bool isActiveOutcropSeepage = false;
};

} // namespace derivean::engine::mesoscaleIncision
