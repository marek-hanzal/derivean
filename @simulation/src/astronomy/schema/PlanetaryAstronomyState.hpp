#pragma once

#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/schema/DoubleDoubleValue.hpp"
#include "math/schema/Vector3Double.hpp"
#include "solar-orbit/schema/SolarOrbitElements.hpp"

namespace derivean::simulation::astronomy {

// Authoritative instantaneous planetary astronomy state at elapsedSimulationClock.
struct PlanetaryAstronomyState {
    double geologicalAgeSeconds = 0.0;
    SolarOrbitElements solarOrbit;
    double sunDistanceMeters = astronomicalUnitMeters;
    double referenceSolarIrradianceWattsPerSquareMeter = 972.142857;
    double earthMoonDistanceMeters = 25484000.0;
    double spinAngularVelocityRadiansPerSecond = 3.3695e-4;
    double siderealDaySeconds = 18647.0;
    double solarDaySeconds = 18658.0;
    DoubleDoubleValue elapsedMeanSolarDays{};
    double integratedSpinAngleRadians = 0.0;
    double orbitalLongitudeRadians = 0.0;
    double solarDeclinationRadians = 0.0;
    double subsolarWestAngleRadians = 0.0;          // Smooth unwrapped phi_init + phi_rot(t) - alpha(lambda(t))
    double wrappedSpinPhaseRadians = 0.0;           // Orientation of the prime meridian, including the initial phase.
    double wrappedIntegratedSpinAngleRadians = 0.0; // High-precision (-pi, pi] spin phase across deep epochs (#132)
    double wrappedOrbitalLongitudeRadians = 0.0; // High-precision (-pi, pi] orbital longitude across deep epochs (#132)
    double wrappedSubsolarWestAngleRadians =
        0.0; // High-precision (-pi, pi] subsolar west angle across deep epochs (#132)
    math::Vector3Double sunDirectionUnit{1.0, 0.0, 0.0};
};

} // namespace derivean::simulation::astronomy
