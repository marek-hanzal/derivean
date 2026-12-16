#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::simulation::astronomy {

// J2000 mean Keplerian orbital elements and centennial rates (Standish 1992, Table 1; Park et al. 2021),
// early Nice-model giant-planet semi-major axes (Tsiganis et al. 2005; Gomes et al. 2005), NASA/JPL mean
// radii, and V(1,0) absolute visual magnitudes (Mallama & Hilton 2018).
struct SolarSystemPlanetElements {
    double semimajorAxisAstronomicalUnits = 1.0;
    double semimajorAxisRatePerCentury = 0.0;
    double earlyNiceModelSemimajorAxisAstronomicalUnits = 1.0;
    double eccentricity = 0.0;
    double eccentricityRatePerCentury = 0.0;
    double inclinationDegrees = 0.0;
    double inclinationRateDegreesPerCentury = 0.0;
    double meanLongitudeDegrees = 0.0;
    double meanLongitudeRateDegreesPerCentury = 0.0;
    double perihelionLongitudeDegrees = 0.0;
    double perihelionLongitudeRateDegreesPerCentury = 0.0;
    double ascendingNodeLongitudeDegrees = 0.0;
    double ascendingNodeLongitudeRateDegreesPerCentury = 0.0;
    double meanRadiusMeters = 0.0;
    double absoluteVisualMagnitude = 0.0;
    math::Vector3Double chromaticityLinearRgb{1.0, 1.0, 1.0};
};

} // namespace derivean::simulation::astronomy
