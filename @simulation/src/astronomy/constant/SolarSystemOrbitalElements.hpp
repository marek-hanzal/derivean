#pragma once

#include "astronomy/schema/SolarSystemPlanetElements.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "math/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>

namespace derivean::simulation::astronomy {

inline constexpr std::size_t mercuryPlanetIndex = 0U;
inline constexpr std::size_t venusPlanetIndex = 1U;
inline constexpr std::size_t marsPlanetIndex = 2U;
inline constexpr std::size_t jupiterPlanetIndex = 3U;
inline constexpr std::size_t saturnPlanetIndex = 4U;
inline constexpr std::size_t uranusPlanetIndex = 5U;
inline constexpr std::size_t neptunePlanetIndex = 6U;

// Seconds in one Julian century (36,525 Julian days; IAU exact definition).
inline constexpr double secondsPerJulianCentury = 36'525.0 * chronology::secondsPerJulianDay;

// Planet generation horizon aligns to the December solstice (10.605 days before J2000.0).
inline constexpr double solsticeOffsetBeforeJ2000Seconds = 10.605 * chronology::secondsPerJulianDay;

// Smooth Nice-model outer giant-planet migration window (Tsiganis et al. 2005; Gomes et al. 2005):
// transitions smoothly across 450 Myr..750 Myr from compact early giant orbits to modern J2000 values.
inline constexpr double niceModelMigrationStartSeconds = 450.0e6 * chronology::secondsPerJulianYear;
inline constexpr double niceModelMigrationEndSeconds = 750.0e6 * chronology::secondsPerJulianYear;

// J2000 ecliptic unit vector of Saturn's north rotational/ring pole (Archinal et al. 2018, IAU WGCCRE:
// right ascension = 40.589 deg, declination = 83.537 deg rotated by J2000 obliquity 23.439291 deg).
inline constexpr math::Vector3Double saturnRingNorthEclipticUnit{0.0854788, 0.4624417, 0.8825197};

// Verbatim NASA/JPL Table 1 (Standish 1992; 1800-2050 AD) mean Keplerian elements for the mean
// ecliptic and equinox of J2000, NASA/JPL volumetric mean radii, Nice-model compact early giant
// semi-major axes, and Mallama & Hilton (2018) V(1,0) magnitudes.
inline constexpr std::array<SolarSystemPlanetElements, 7U> solarSystemPlanetElements{{
    // 0: Mercury
    {
        .semimajorAxisAstronomicalUnits = 0.38709927,
        .semimajorAxisRatePerCentury = 0.00000037,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 0.38709927,
        .eccentricity = 0.20563593,
        .eccentricityRatePerCentury = 0.00001906,
        .inclinationDegrees = 7.00497902,
        .inclinationRateDegreesPerCentury = -0.00594749,
        .meanLongitudeDegrees = 252.25032350,
        .meanLongitudeRateDegreesPerCentury = 149'472.67411175,
        .perihelionLongitudeDegrees = 77.45779628,
        .perihelionLongitudeRateDegreesPerCentury = 0.16047689,
        .ascendingNodeLongitudeDegrees = 48.33076593,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.12534081,
        .meanRadiusMeters = 2'439'700.0,
        .absoluteVisualMagnitude = -0.613,
        .chromaticityLinearRgb = {0.95, 0.88, 0.78},
    },
    // 1: Venus
    {
        .semimajorAxisAstronomicalUnits = 0.72333566,
        .semimajorAxisRatePerCentury = 0.00000390,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 0.72333566,
        .eccentricity = 0.00677672,
        .eccentricityRatePerCentury = -0.00004107,
        .inclinationDegrees = 3.39467605,
        .inclinationRateDegreesPerCentury = -0.00078890,
        .meanLongitudeDegrees = 181.97909950,
        .meanLongitudeRateDegreesPerCentury = 58'517.81538729,
        .perihelionLongitudeDegrees = 131.60246718,
        .perihelionLongitudeRateDegreesPerCentury = 0.00268329,
        .ascendingNodeLongitudeDegrees = 76.67984255,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.27769418,
        .meanRadiusMeters = 6'051'800.0,
        .absoluteVisualMagnitude = -4.384,
        .chromaticityLinearRgb = {1.00, 0.96, 0.86},
    },
    // 2: Mars (mean longitude -4.55343205 deg -> 355.44656795 deg; perihelion -23.94362959 deg -> 336.05637041 deg)
    {
        .semimajorAxisAstronomicalUnits = 1.52371034,
        .semimajorAxisRatePerCentury = 0.00001847,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 1.52371034,
        .eccentricity = 0.09339410,
        .eccentricityRatePerCentury = 0.00007882,
        .inclinationDegrees = 1.84969142,
        .inclinationRateDegreesPerCentury = -0.00813131,
        .meanLongitudeDegrees = 355.44656795,
        .meanLongitudeRateDegreesPerCentury = 19'140.30268499,
        .perihelionLongitudeDegrees = 336.05637041,
        .perihelionLongitudeRateDegreesPerCentury = 0.44441088,
        .ascendingNodeLongitudeDegrees = 49.55953891,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.29257343,
        .meanRadiusMeters = 3'389'500.0,
        .absoluteVisualMagnitude = -1.601,
        .chromaticityLinearRgb = {1.00, 0.46, 0.24},
    },
    // 3: Jupiter
    {
        .semimajorAxisAstronomicalUnits = 5.20288700,
        .semimajorAxisRatePerCentury = -0.00011607,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 5.45,
        .eccentricity = 0.04838624,
        .eccentricityRatePerCentury = -0.00013253,
        .inclinationDegrees = 1.30439695,
        .inclinationRateDegreesPerCentury = -0.00183714,
        .meanLongitudeDegrees = 34.39644051,
        .meanLongitudeRateDegreesPerCentury = 3'034.74612775,
        .perihelionLongitudeDegrees = 14.72847983,
        .perihelionLongitudeRateDegreesPerCentury = 0.21252668,
        .ascendingNodeLongitudeDegrees = 100.47390909,
        .ascendingNodeLongitudeRateDegreesPerCentury = 0.20469106,
        .meanRadiusMeters = 69'911'000.0,
        .absoluteVisualMagnitude = -9.395,
        .chromaticityLinearRgb = {1.00, 0.90, 0.72},
    },
    // 4: Saturn
    {
        .semimajorAxisAstronomicalUnits = 9.53667594,
        .semimajorAxisRatePerCentury = -0.00125060,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 8.65,
        .eccentricity = 0.05386179,
        .eccentricityRatePerCentury = -0.00050991,
        .inclinationDegrees = 2.48599187,
        .inclinationRateDegreesPerCentury = 0.00193609,
        .meanLongitudeDegrees = 49.95424423,
        .meanLongitudeRateDegreesPerCentury = 1'222.49362201,
        .perihelionLongitudeDegrees = 92.59887831,
        .perihelionLongitudeRateDegreesPerCentury = -0.41897216,
        .ascendingNodeLongitudeDegrees = 113.66242448,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.28867794,
        .meanRadiusMeters = 58'232'000.0,
        .absoluteVisualMagnitude = -8.914,
        .chromaticityLinearRgb = {1.00, 0.86, 0.58},
    },
    // 5: Uranus
    {
        .semimajorAxisAstronomicalUnits = 19.18916464,
        .semimajorAxisRatePerCentury = -0.00196176,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 12.00,
        .eccentricity = 0.04725744,
        .eccentricityRatePerCentury = -0.00004397,
        .inclinationDegrees = 0.77263783,
        .inclinationRateDegreesPerCentury = -0.00242939,
        .meanLongitudeDegrees = 313.23810451,
        .meanLongitudeRateDegreesPerCentury = 428.48202785,
        .perihelionLongitudeDegrees = 170.95427630,
        .perihelionLongitudeRateDegreesPerCentury = 0.40805281,
        .ascendingNodeLongitudeDegrees = 74.01692503,
        .ascendingNodeLongitudeRateDegreesPerCentury = 0.04240589,
        .meanRadiusMeters = 25'362'000.0,
        .absoluteVisualMagnitude = -7.110,
        .chromaticityLinearRgb = {0.58, 0.91, 0.98},
    },
    // 6: Neptune (mean longitude -55.12002969 deg -> 304.87997031 deg)
    {
        .semimajorAxisAstronomicalUnits = 30.06992276,
        .semimajorAxisRatePerCentury = 0.00026291,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 16.50,
        .eccentricity = 0.00859048,
        .eccentricityRatePerCentury = 0.00005105,
        .inclinationDegrees = 1.77004347,
        .inclinationRateDegreesPerCentury = 0.00035372,
        .meanLongitudeDegrees = 304.87997031,
        .meanLongitudeRateDegreesPerCentury = 218.45945325,
        .perihelionLongitudeDegrees = 44.96476227,
        .perihelionLongitudeRateDegreesPerCentury = -0.32241464,
        .ascendingNodeLongitudeDegrees = 131.78422574,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.00508664,
        .meanRadiusMeters = 24'622'000.0,
        .absoluteVisualMagnitude = -7.000,
        .chromaticityLinearRgb = {0.36, 0.60, 1.00},
    },
}};

// Deterministic Halley-class periodic Great Comet elements anchored so perihelion passages
// naturally cross the inner Solar System around modern and periodic deep-time epochs.
inline constexpr double periodicCometPerihelionDistanceAstronomicalUnits = 0.586;
inline constexpr double periodicCometEccentricity = 0.925;
inline constexpr double periodicCometInclinationDegrees = 28.5;
inline constexpr double periodicCometAscendingNodeDegrees = 148.0;
inline constexpr double periodicCometArgumentOfPerihelionDegrees = 112.0;
inline constexpr double periodicCometPerihelionLeadBeforeGenerationEndDays = 22.0;
inline constexpr double periodicCometSublimationCutoffAstronomicalUnits = 3.2;

} // namespace derivean::simulation::astronomy
