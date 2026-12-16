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

// Standish (1992) Table 1 (1800-2050 AD) mean Keplerian elements, NASA/JPL volumetric mean radii,
// Nice-model compact early giant semi-major axes, and Mallama & Hilton (2018) V(1,0) magnitudes.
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
        .meanLongitudeRateDegreesPerCentury = 149'474.07224258,
        .perihelionLongitudeDegrees = 77.45645908,
        .perihelionLongitudeRateDegreesPerCentury = 0.16047689,
        .ascendingNodeLongitudeDegrees = 48.33165998,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.12534081,
        .meanRadiusMeters = 2'439'700.0,
        .absoluteVisualMagnitude = -0.613,
        .chromaticityLinearRgb = {0.95, 0.88, 0.78},
    },
    // 1: Venus
    {
        .semimajorAxisAstronomicalUnits = 0.72333566,
        .semimajorAxisRatePerCentury = 0.00000039,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 0.72333566,
        .eccentricity = 0.00677323,
        .eccentricityRatePerCentury = -0.00004938,
        .inclinationDegrees = 3.39471530,
        .inclinationRateDegreesPerCentury = -0.00078890,
        .meanLongitudeDegrees = 181.97970850,
        .meanLongitudeRateDegreesPerCentury = 58'517.81567600,
        .perihelionLongitudeDegrees = 131.53298444,
        .perihelionLongitudeRateDegreesPerCentury = 0.00268291,
        .ascendingNodeLongitudeDegrees = 76.68069365,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.27769518,
        .meanRadiusMeters = 6'051'800.0,
        .absoluteVisualMagnitude = -4.384,
        .chromaticityLinearRgb = {1.00, 0.96, 0.86},
    },
    // 2: Mars
    {
        .semimajorAxisAstronomicalUnits = 1.52366231,
        .semimajorAxisRatePerCentury = 0.00000722,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 1.52366231,
        .eccentricity = 0.09341233,
        .eccentricityRatePerCentury = 0.00011902,
        .inclinationDegrees = 1.84969142,
        .inclinationRateDegreesPerCentury = -0.00813131,
        .meanLongitudeDegrees = 355.45331750,
        .meanLongitudeRateDegreesPerCentury = 19'140.29933134,
        .perihelionLongitudeDegrees = 336.04084391,
        .perihelionLongitudeRateDegreesPerCentury = 0.44441088,
        .ascendingNodeLongitudeDegrees = 49.57854721,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.29257343,
        .meanRadiusMeters = 3'389'500.0,
        .absoluteVisualMagnitude = -1.601,
        .chromaticityLinearRgb = {1.00, 0.46, 0.24},
    },
    // 3: Jupiter
    {
        .semimajorAxisAstronomicalUnits = 5.20336301,
        .semimajorAxisRatePerCentury = 0.00060737,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 5.45,
        .eccentricity = 0.04839266,
        .eccentricityRatePerCentury = -0.00012880,
        .inclinationDegrees = 1.30530416,
        .inclinationRateDegreesPerCentury = -0.00197492,
        .meanLongitudeDegrees = 34.35151874,
        .meanLongitudeRateDegreesPerCentury = 3'034.90571365,
        .perihelionLongitudeDegrees = 14.75385989,
        .perihelionLongitudeRateDegreesPerCentury = 0.21252668,
        .ascendingNodeLongitudeDegrees = 100.55615014,
        .ascendingNodeLongitudeRateDegreesPerCentury = 0.30465741,
        .meanRadiusMeters = 69'911'000.0,
        .absoluteVisualMagnitude = -9.395,
        .chromaticityLinearRgb = {1.00, 0.90, 0.72},
    },
    // 4: Saturn
    {
        .semimajorAxisAstronomicalUnits = 9.53707032,
        .semimajorAxisRatePerCentury = -0.00303057,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 8.65,
        .eccentricity = 0.05415060,
        .eccentricityRatePerCentury = -0.00036762,
        .inclinationDegrees = 2.48446152,
        .inclinationRateDegreesPerCentury = 0.00115169,
        .meanLongitudeDegrees = 50.07744430,
        .meanLongitudeRateDegreesPerCentury = 1'222.11379404,
        .perihelionLongitudeDegrees = 92.43194514,
        .perihelionLongitudeRateDegreesPerCentury = -0.41897216,
        .ascendingNodeLongitudeDegrees = 113.71504517,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.28867794,
        .meanRadiusMeters = 58'232'000.0,
        .absoluteVisualMagnitude = -8.914,
        .chromaticityLinearRgb = {1.00, 0.86, 0.58},
    },
    // 5: Uranus
    {
        .semimajorAxisAstronomicalUnits = 19.19126393,
        .semimajorAxisRatePerCentury = 0.00152014,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 12.00,
        .eccentricity = 0.04716771,
        .eccentricityRatePerCentury = -0.00019150,
        .inclinationDegrees = 0.76986419,
        .inclinationRateDegreesPerCentury = -0.00229372,
        .meanLongitudeDegrees = 314.05500511,
        .meanLongitudeRateDegreesPerCentury = 428.46699831,
        .perihelionLongitudeDegrees = 170.96424051,
        .perihelionLongitudeRateDegreesPerCentury = 0.40805281,
        .ascendingNodeLongitudeDegrees = 74.22988319,
        .ascendingNodeLongitudeRateDegreesPerCentury = 0.42520845,
        .meanRadiusMeters = 25'362'000.0,
        .absoluteVisualMagnitude = -7.110,
        .chromaticityLinearRgb = {0.58, 0.91, 0.98},
    },
    // 6: Neptune
    {
        .semimajorAxisAstronomicalUnits = 30.06896348,
        .semimajorAxisRatePerCentury = -0.00125196,
        .earlyNiceModelSemimajorAxisAstronomicalUnits = 16.50,
        .eccentricity = 0.00858587,
        .eccentricityRatePerCentury = 0.00002525,
        .inclinationDegrees = 1.76917436,
        .inclinationRateDegreesPerCentury = -0.00000931,
        .meanLongitudeDegrees = 304.34866548,
        .meanLongitudeRateDegreesPerCentury = 218.48620018,
        .perihelionLongitudeDegrees = 44.97135032,
        .perihelionLongitudeRateDegreesPerCentury = -0.36075908,
        .ascendingNodeLongitudeDegrees = 131.78068700,
        .ascendingNodeLongitudeRateDegreesPerCentury = -0.00587556,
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
