#include "SimulationTestSupport.hpp"
#include "astronomy/constant/AstronomicalUnit.hpp"
#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "solar-orbit/fn/EarthSolarOrbit.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "solar-orbit/fn/SolarOrbitGeometry.hpp"
#include <cmath>
#include <numbers>

namespace derivean::simulation::test {

int runSolarOrbitTests() {
    using namespace astronomy;
    int failures = 0;
    const auto orbit = makeInitialOrbitConfiguration();
    const auto skyAfterSolstice = [&](double seconds) {
        return evaluatePlanetSkyAstronomy(orbit, {chronology::planetGenerationEnd.epochSeconds, seconds});
    };
    // Independent 2000 December solstice to 2001 events (USNO and Espenak, see credits).
    // Compare at their offsets from our solstice, without assigning a civil epoch to the game.
    const auto january = skyAfterSolstice(1'192'500.0);
    const auto july = skyAfterSolstice(16'848'000.0);
    requireSimulationNear(failures, "Sun distance at 2001 perihelion offset",
                          math::computeVectorLength(january.earthCenteredSunPositionMeters) / astronomicalUnitMeters,
                          0.9832860, 0.0001, "AU");
    requireSimulationNear(failures, "Sun distance at 2001 aphelion offset",
                          math::computeVectorLength(july.earthCenteredSunPositionMeters) / astronomicalUnitMeters,
                          1.0166426, 0.0001, "AU");
    requireSimulationNear(failures, "Solar declination at March equinox offset",
                          skyAfterSolstice(7'689'240.0).planet.solarDeclinationRadians, 0.0, 0.0003, "radians");
    requireSimulationNear(failures, "Solar declination at September equinox offset",
                          skyAfterSolstice(23'794'020.0).planet.solarDeclinationRadians, 0.0, 0.0003, "radians");
    // Controlled ellipses use the very same solver. Check a non-apsidal point
    // with prescribed eccentric anomaly pi/2. Then M = pi/2 - e and r = a.
    const SolarOrbitElements ellipse{.eccentricity = 0.06, .perihelionLongitudeRadians = -std::numbers::pi};
    const double meanAnomaly = std::numbers::pi / 2.0 - ellipse.eccentricity;
    double radius;
    const auto correction = solarEquationOfCenter(meanAnomaly, ellipse, radius);
    requireSimulationNear(failures, "Eccentric anomaly pi/2", radius, 1.0, 1e-14, "semimajor axes");
    requireSimulationNear(failures, "True longitude at E=pi/2", meanAnomaly + correction,
                          std::acos(-ellipse.eccentricity), 1e-14, "radians");

    const double perihelionCorrection = solarEquationOfCenter(0.0, ellipse, radius);
    requireSimulationNear(failures, "Perihelion distance", radius, 0.94, 1e-14, "semimajor axes");
    const double aphelionCorrection = solarEquationOfCenter(std::numbers::pi, ellipse, radius);
    requireSimulationNear(failures, "Aphelion distance", radius, 1.06, 1e-14, "semimajor axes");
    requireSimulationCondition(failures, std::abs(perihelionCorrection) + std::abs(aphelionCorrection) < 1e-14,
                               "Mean and true anomaly coincide at both apsides");

    // Original La2004 rows, including a longitude wrapping from 345 to 1 degree.
    constexpr double millennium = 1000.0 * chronology::secondsPerJulianYear;
    const auto ancient = earthSolarOrbit(-45'000.0 * millennium);
    const auto limit = earthSolarOrbit(-40'000.0 * millennium);
    const auto modern = earthSolarOrbit(0.0);
    const auto future = earthSolarOrbit(20'000.0 * millennium);
    requireSimulationCondition(
        failures,
        ancient.usesBoundaryElements && !limit.usesBoundaryElements && ancient.eccentricity == limit.eccentricity &&
            ancient.axialObliquityRadians == limit.axialObliquityRadians &&
            ancient.perihelionLongitudeRadians == limit.perihelionLongitudeRadians && !future.usesBoundaryElements &&
            earthSolarOrbit(20'001.0 * millennium).usesBoundaryElements,
        "The nearest supported ellipse continues beyond both table limits");
    requireSimulationNear(failures, "La2004 eccentricity at minus 40 Myr", limit.eccentricity, 0.02682647819556797,
                          1e-15, "dimensionless");
    requireSimulationNear(failures, "La2004 tilt at J2000", modern.axialObliquityRadians, 0.4090928042223415, 1e-15,
                          "radians");
    const auto acrossWrap = earthSolarOrbit(-6.5 * millennium);
    requireSimulationCondition(failures,
                               acrossWrap.perihelionLongitudeRadians > -0.27 &&
                                   acrossWrap.perihelionLongitudeRadians < 0.025 && acrossWrap.eccentricity > 0.018,
                               "Perihelion crosses zero along the short arc between minus 7 and minus 6 kyr");

    // Normal irradiance follows geometric dilution once. The receiver can also be the Moon.
    requireSimulationNear(failures, "Two astronomical units",
                          solarIrradianceAtDistance(1361.0, 2.0 * astronomicalUnitMeters), 340.25, 1e-12, "W/m²");
    const auto moonDistance = math::computeVectorLength(
        math::subtractVectors(january.earthCenteredSunPositionMeters, january.moon.earthCenteredPositionMeters));
    const auto moon = observeMoon(january, {});
    requireSimulationNear(failures, "Moon irradiance referred back to one astronomical unit",
                          moon.incidentSolarWattsPerSquareMeter * std::pow(moonDistance / astronomicalUnitMeters, 2),
                          january.planet.referenceSolarIrradianceWattsPerSquareMeter, 1e-10, "W/m²");
    return failures;
}
} // namespace derivean::simulation::test
