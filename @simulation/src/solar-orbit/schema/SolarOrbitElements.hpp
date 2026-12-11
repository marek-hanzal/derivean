#pragma once

namespace derivean::simulation::astronomy {

// Heliocentric longitude of Earth's perihelion from the moving equinox.
struct SolarOrbitElements {
    enum class Source { Prescribed, La2004, Boundary };
    double eccentricity = 0.0;
    double axialObliquityRadians = 0.0;
    double perihelionLongitudeRadians = 0.0;
    Source source = Source::Prescribed;
};

} // namespace derivean::simulation::astronomy
