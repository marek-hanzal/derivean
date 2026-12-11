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
    using Source = SolarOrbitElements::Source;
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
    const auto ancient = earthSolarOrbit({-45'000.0 * millennium});
    const auto limit = earthSolarOrbit({-40'000.0 * millennium});
    const auto modern = earthSolarOrbit({0.0});
    const auto future = earthSolarOrbit({20'000.0 * millennium});
    requireSimulationCondition(failures,
                               ancient.source == Source::Boundary && limit.source == Source::La2004 &&
                                   ancient.eccentricity == limit.eccentricity &&
                                   ancient.axialObliquityRadians == limit.axialObliquityRadians &&
                                   ancient.perihelionLongitudeRadians == limit.perihelionLongitudeRadians &&
                                   future.source == Source::La2004 &&
                                   earthSolarOrbit({20'001.0 * millennium}).source == Source::Boundary,
                               "The nearest supported ellipse continues beyond both table limits");
    requireSimulationNear(failures, "La2004 eccentricity at minus 40 Myr", limit.eccentricity, 0.02682647819556797,
                          1e-15, "dimensionless");
    requireSimulationNear(failures, "La2004 tilt at J2000", modern.axialObliquityRadians, 0.4090928042223415, 1e-15,
                          "radians");
    const auto acrossWrap = earthSolarOrbit({-6.5 * millennium});
    // Independent Neville interpolation on IMCCE rows -10 through -3 kyr.
    requireSimulationNear(failures, "Interpolated eccentricity at minus 6.5 kyr", acrossWrap.eccentricity,
                          0.018847555466331687, 2e-15, "dimensionless");
    requireSimulationNear(failures, "Perihelion across longitude wrap", acrossWrap.perihelionLongitudeRadians,
                          -0.11952475075759224, 2e-14, "radians");
    requireSimulationNear(failures, "Interpolated tilt at minus 6.5 kyr", acrossWrap.axialObliquityRadians,
                          0.42126325931102643, 2e-15, "radians");

    // One 128 Hz pulse is smaller than the spacing between binary64 seconds here.
    constexpr double pulse = 1.0 / 128.0;
    const auto outside = [&](double millennia, double offset) {
        const time::SimulationClock instant{chronology::planetGenerationEnd.epochSeconds + millennia * millennium,
                                            offset};
        return evaluatePlanetaryAstronomy(orbit, instant).solarOrbit.source == Source::Boundary;
    };
    requireSimulationCondition(failures,
                               outside(-40'000.0, -pulse) && !outside(-40'000.0, 0.0) && !outside(-40'000.0, pulse),
                               "Exact source boundary one pulse around minus 40 Myr");
    requireSimulationCondition(failures,
                               !outside(20'000.0, -pulse) && !outside(20'000.0, 0.0) && outside(20'000.0, pulse),
                               "Exact source boundary one pulse around plus 20 Myr");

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
