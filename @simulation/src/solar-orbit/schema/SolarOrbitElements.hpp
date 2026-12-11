#pragma once

namespace derivean::simulation::astronomy {

// Heliocentric longitude of Earth's perihelion from the moving equinox.
struct SolarOrbitElements {
    double eccentricity = 0.0;
    double axialObliquityRadians = 0.0;
    double perihelionLongitudeRadians = 0.0;
    bool usesBoundaryElements = false;
};

} // namespace derivean::simulation::astronomy
