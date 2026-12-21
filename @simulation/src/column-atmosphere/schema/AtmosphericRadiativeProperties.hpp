#pragma once

namespace derivean::simulation::columnAtmosphere {

// Composition-dependent greenhouse and shortwave radiative properties passed to column-thermal each substep.
struct AtmosphericRadiativeProperties {
    double infraredOpticalDepth = 0.0;
    double greenhouseBlanketingFactor = 1.0;
    double atmosphericShortwaveAlbedo = 0.0;
    double effectiveBondAlbedo = 0.08;
    double meridionalHeatTransportFactor = 0.0;
    double steamSaturationFraction = 0.0;
    double hazeOpticalFraction = 0.0;
    double silicateCondensateFraction = 0.0;
};

} // namespace derivean::simulation::columnAtmosphere
