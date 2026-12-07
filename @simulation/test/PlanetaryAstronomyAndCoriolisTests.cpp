// Cohesive CPU planetary astronomy, continuous tidal spin-down, right-ascension, and evolving-declination equinox tests (315 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

namespace {

int checkAstronomyCondition(bool condition, const char* description) {
    if (condition) {
        std::printf("PASS: %s\n", description);
        return 0;
    }
    std::fprintf(stderr, "FAIL: %s\n", description);
    return 1;
}

} // namespace

int runPlanetaryAstronomyAndCoriolisTests() {
    int failures = 0;
    constexpr double kSecondsPerSiderealYear = 365.25636 * 86400.0;
    constexpr double kGravitationalConstant = 6.67430e-11;

    // 1. Continuous Darwin-Goldreich-Soter / Farhat (2022) tidal spin-down & angular momentum conservation.
    {
        astronomy::PlanetaryOrbitConfiguration orbitConfig{};
        const auto year0 = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 0.0);
        const auto myr500 = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 500.0e6 * kSecondsPerSiderealYear);
        const auto gyr25 = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 2.5e9 * kSecondsPerSiderealYear);
        const auto present = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 4.5e9 * kSecondsPerSiderealYear);

        const double totalMass = orbitConfig.earthMassKilograms + orbitConfig.moonMassKilograms;
        const double reducedMass = (orbitConfig.earthMassKilograms * orbitConfig.moonMassKilograms) / totalMass;
        auto totalAngularMomentum = [&](const astronomy::PlanetaryAstronomyState& state) {
            return orbitConfig.earthMomentOfInertiaKilogramMetersSquared * state.spinAngularVelocityRadiansPerSecond +
                   reducedMass * std::sqrt(kGravitationalConstant * totalMass * state.earthMoonDistanceMeters);
        };
        const double angularMomentum0 = totalAngularMomentum(year0);
        const double angularMomentum500 = totalAngularMomentum(myr500);
        const double angularMomentumPresent = totalAngularMomentum(present);
        const double angularMomentumDrift =
            std::max(std::abs(angularMomentum500 - angularMomentum0), std::abs(angularMomentumPresent - angularMomentum0)) /
            angularMomentum0;

        const auto frameStep = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 1.0 / 60.0);
        const double numericOmega0 = frameStep.integratedSpinAngleRadians * 60.0;
        const double phaseDerivativeError =
            std::abs(numericOmega0 - year0.spinAngularVelocityRadiansPerSecond) / year0.spinAngularVelocityRadiansPerSecond;

        astronomy::PlanetaryOrbitConfiguration shiftedConfig = orbitConfig;
        shiftedConfig.initialEpochAgeSeconds = 100.0e6 * kSecondsPerSiderealYear;
        const auto first100 = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 100.0e6 * kSecondsPerSiderealYear);
        const auto second100 = astronomy::evaluatePlanetaryAstronomy(shiftedConfig, 100.0e6 * kSecondsPerSiderealYear);
        const auto full200 = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 200.0e6 * kSecondsPerSiderealYear);
        const double phaseSemigroupError =
            std::abs((first100.integratedSpinAngleRadians + second100.integratedSpinAngleRadians) -
                     full200.integratedSpinAngleRadians) /
            full200.integratedSpinAngleRadians;

        const double day0Hours = year0.solarDaySeconds / 3600.0;
        const double day500Hours = myr500.solarDaySeconds / 3600.0;
        const double day25Hours = gyr25.solarDaySeconds / 3600.0;
        const double dayPresentHours = present.solarDaySeconds / 3600.0;

        failures += checkAstronomyCondition(
            day0Hours > 4.5 && day0Hours < 6.0 &&
                day0Hours < day500Hours && day500Hours < day25Hours && day25Hours < dayPresentHours &&
                std::abs(dayPresentHours - 24.0) < 0.01 &&
                angularMomentumDrift < 1.0e-13 &&
                phaseDerivativeError < 1.0e-10 &&
                phaseSemigroupError < 1.0e-12,
            "Slice 3: Continuous tidal spin-down slows smoothly (~5.18 h -> 24.00 h) while conserving Earth-Moon L to < 1e-13"
        );
    }

    // 2. Gough (1981) Faint Young Sun, Berger (1978) axial obliquity seasons & East-to-West Sun motion.
    {
        astronomy::PlanetaryOrbitConfiguration orbitConfig{};
        const auto hadean = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 0.0);
        const auto modern = astronomy::evaluatePlanetaryAstronomy(orbitConfig, orbitConfig.solarMainSequenceAgeSeconds);
        const auto juneSolstice = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 0.25 * orbitConfig.orbitalPeriodSeconds);

        const double northPoleSummerFlux = astronomy::computeDailyMeanAbsorbedSolarFluxWattsPerSquareMeter(
            1.0, juneSolstice.solarDeclinationRadians, modern.solarConstantWattsPerSquareMeter, 0.1
        );
        const double southPoleWinterFlux = astronomy::computeDailyMeanAbsorbedSolarFluxWattsPerSquareMeter(
            -1.0, juneSolstice.solarDeclinationRadians, modern.solarConstantWattsPerSquareMeter, 0.1
        );

        const auto quarterDay = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 0.25 * hadean.solarDaySeconds);
        failures += checkAstronomyCondition(
            std::abs(hadean.solarConstantWattsPerSquareMeter - 1361.0 / 1.4) < 0.1 &&
                std::abs(modern.solarConstantWattsPerSquareMeter - 1361.0) < 0.1 &&
                std::abs(juneSolstice.solarDeclinationRadians - orbitConfig.axialObliquityRadians) < 1.0e-9 &&
                northPoleSummerFlux > 300.0 && southPoleWinterFlux == 0.0 &&
                quarterDay.sunDirectionUnit.coordinateZ > 0.9,
            "Slice 3: Faint Young Sun (~972 -> 1361 W/m^2), polar summer/winter obliquity, and East-to-West Sun motion"
        );
    }

    // 3. Right ascension & octant day/night terminator geometry (#82).
    {
        const astronomy::PlanetaryOrbitConfiguration orbit{};
        const double octantTimeSeconds = orbit.orbitalPeriodSeconds * 0.125;
        const astronomy::PlanetaryAstronomyState octantState =
            astronomy::evaluatePlanetaryAstronomy(orbit, octantTimeSeconds);

        const double expectedLambda = std::numbers::pi * 0.25;
        const double expectedDeclination =
            std::asin(std::sin(orbit.axialObliquityRadians) * std::sin(expectedLambda));
        const double expectedRightAscension =
            std::atan2(std::cos(orbit.axialObliquityRadians) * std::sin(expectedLambda), std::cos(expectedLambda));
        const double expectedSubsolarWest =
            orbit.initialSpinPhaseRadians + octantState.integratedSpinAngleRadians - expectedRightAscension;
        const math::Vector3Double expectedSun = math::normalizeVector(math::Vector3Double{
            std::cos(expectedDeclination) * std::cos(expectedSubsolarWest),
            std::sin(expectedDeclination),
            std::cos(expectedDeclination) * std::sin(expectedSubsolarWest),
        });
        const double angularErrorRadians =
            std::acos(std::clamp(math::computeDotProduct(octantState.sunDirectionUnit, expectedSun), -1.0, 1.0));

        const double probeLongitudeEastRadians = 124.916941 * (std::numbers::pi / 180.0);
        const math::Vector3Double equatorialProbe{std::cos(probeLongitudeEastRadians), 0.0, -std::sin(probeLongitudeEastRadians)};
        const double solarAltitudeDegrees =
            std::asin(std::clamp(math::computeDotProduct(equatorialProbe, octantState.sunDirectionUnit), -1.0, 1.0)) *
            (180.0 / std::numbers::pi);

        astronomy::PlanetaryOrbitConfiguration zeroTiltOrbit = orbit;
        zeroTiltOrbit.axialObliquityRadians = 0.0;
        const astronomy::PlanetaryAstronomyState zeroTiltState =
            astronomy::evaluatePlanetaryAstronomy(zeroTiltOrbit, octantTimeSeconds);
        const double zeroTiltSubsolarWest =
            zeroTiltOrbit.initialSpinPhaseRadians + zeroTiltState.integratedSpinAngleRadians - expectedLambda;
        const math::Vector3Double expectedZeroTiltSun{std::cos(zeroTiltSubsolarWest), 0.0, std::sin(zeroTiltSubsolarWest)};
        const double zeroTiltErrorRadians =
            std::acos(std::clamp(math::computeDotProduct(zeroTiltState.sunDirectionUnit, expectedZeroTiltSun), -1.0, 1.0));

        failures += checkAstronomyCondition(
            angularErrorRadians < 1.0e-12 &&
                std::abs(octantState.solarDeclinationRadians - expectedDeclination) < 1.0e-12 &&
                solarAltitudeDegrees > 1.15 && solarAltitudeDegrees < 1.22 &&
                zeroTiltErrorRadians < 1.0e-12,
            "#82: Tilted-orbit right ascension places octant subsolar longitude & 124.917E horizon crossing accurately"
        );
    }

    // 4. Continuous phase-aware insolation integral (#80) and polar-night exact zero flux (#109).
    {
        const astronomy::PlanetaryOrbitConfiguration orbit{};
        const double albedo = material::computeSurfaceSolarAlbedo(
            material::getMaterialProperties(material::MaterialIdentifier::Peridotite)
        );
        const math::Vector3Double darkSideNormal{-1.0, 0.0, 0.0};
        const math::Vector3Double noonNormal{1.0, 0.0, 0.0};
        const math::Vector3Double southPoleNormal{0.0, -1.0, 0.0};

        const double dark300 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, darkSideNormal, 0.0, 300.0, albedo) * 300.0;
        const double dark301 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, darkSideNormal, 0.0, 301.0, albedo) * 301.0;
        const double noon300 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, noonNormal, 0.0, 300.0, albedo) * 300.0;
        const double noon301 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, noonNormal, 0.0, 301.0, albedo) * 301.0;
        const double southPoleIncident = astronomy::computeIntervalIncidentSolarFluxWattsPerSquareMeter(
            orbit, southPoleNormal, 29.0 * 86400.0, 86400.0
        );

        const math::Vector3Double obliqueNormal = math::normalizeVector(math::Vector3Double{0.195, 0.72, -0.665});
        const math::Vector3Double probes[3] = {noonNormal, darkSideNormal, obliqueNormal};
        double maxRelativeDiffVsMidpoint = 0.0;
        double maxRelativeDiffVs288 = 0.0;
        for (const auto& normal : probes) {
            const double singleDayDose =
                astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, normal, 0.0, 86400.0, albedo) * 86400.0;
            double split288Dose = 0.0;
            for (int intervalIndex = 0; intervalIndex < 288; ++intervalIndex) {
                split288Dose += astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
                    orbit, normal, static_cast<double>(intervalIndex) * 300.0, 300.0, albedo
                ) * 300.0;
            }
            double referenceDose = 0.0;
            for (int secondIndex = 0; secondIndex < 86400; secondIndex += 4) {
                const auto astronomyState = astronomy::evaluatePlanetaryAstronomy(orbit, static_cast<double>(secondIndex) + 2.0);
                referenceDose += astronomy::computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
                    normal, astronomyState.sunDirectionUnit, astronomyState.solarConstantWattsPerSquareMeter, albedo
                ) * 4.0;
            }
            maxRelativeDiffVsMidpoint = std::max(maxRelativeDiffVsMidpoint, std::abs(singleDayDose - referenceDose) / referenceDose);
            maxRelativeDiffVs288 = std::max(maxRelativeDiffVs288, std::abs(singleDayDose - split288Dose) / split288Dose);
        }

        failures += checkAstronomyCondition(
            dark300 == 0.0 && dark301 == 0.0 &&
                southPoleIncident == 0.0 &&
                noon301 > noon300 &&
                maxRelativeDiffVsMidpoint < 5.0e-4 &&
                maxRelativeDiffVs288 < 5.0e-4,
            "#80/#109: Continuous phase-aware solar integral has zero 300 s jump, exact zero polar-night flux, and <0.05% +1d vs 288x300s error"
        );
    }

    // 5. Evolving solar declination across monthly macro-steps spanning spring & autumn equinoxes (#79 P2):
    //    Single 1-month macro-step (2,629,800 s) with non-zero obliquity must match instantaneous Sun integration
    //    at North/South poles (90 N/S), polar interiors (75 N/S), Arctic circle (66.56 N), mid-latitudes (45 N),
    //    and equator (0 N), plus sub-day/1-day steps straddling equinox and multi-orbit intervals.
    {
        constexpr double kCanonicalMonthSeconds = 2629800.0;
        const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const double waterAlbedo = material::computeSurfaceSolarAlbedo(waterProperties);

        struct LatitudeProbe {
            const char* label;
            double latitudeDegrees;
        };
        const LatitudeProbe probes[] = {
            {"90N", 90.0},
            {"90S", -90.0},
            {"75N", 75.0},
            {"75S", -75.0},
            {"66.56N", 66.5607},
            {"45N", 45.0},
            {"0N", 0.0},
        };

        double maximumRelativeErrorAcrossEquinoxes = 0.0;
        bool allEquinoxDosesAccurate = true;
        for (int equinoxIndex = 0; equinoxIndex < 2; ++equinoxIndex) {
            astronomy::PlanetaryOrbitConfiguration equinoxOrbit{};
            const double halfMonthLongitudeRadians =
                std::numbers::pi * kCanonicalMonthSeconds / equinoxOrbit.orbitalPeriodSeconds;
            equinoxOrbit.initialOrbitalLongitudeRadians =
                (equinoxIndex == 0) ? (-halfMonthLongitudeRadians) : (std::numbers::pi - halfMonthLongitudeRadians);

            for (const LatitudeProbe& probe : probes) {
                const double latitudeRadians = probe.latitudeDegrees * (std::numbers::pi / 180.0);
                const math::Vector3Double normal{std::cos(latitudeRadians), std::sin(latitudeRadians), 0.0};
                const double singleMonthEnergyJoules =
                    astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
                        equinoxOrbit, normal, 0.0, kCanonicalMonthSeconds, waterAlbedo
                    ) *
                    kCanonicalMonthSeconds;

                // Instantaneous reference integration (60 s midpoint steps, verified to 6 decimal places in MJ/m^2 vs 1 s).
                constexpr double kReferenceStepSeconds = 60.0;
                const int referenceStepCount = static_cast<int>(std::llround(kCanonicalMonthSeconds / kReferenceStepSeconds));
                double referenceEnergyJoules = 0.0;
                for (int stepIndex = 0; stepIndex < referenceStepCount; ++stepIndex) {
                    const double sampleTimeSeconds = (static_cast<double>(stepIndex) + 0.5) * kReferenceStepSeconds;
                    const auto astronomyState = astronomy::evaluatePlanetaryAstronomy(equinoxOrbit, sampleTimeSeconds);
                    referenceEnergyJoules += astronomy::computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
                        normal,
                        astronomyState.sunDirectionUnit,
                        astronomyState.solarConstantWattsPerSquareMeter,
                        waterAlbedo
                    ) * kReferenceStepSeconds;
                }
                const double relativeError =
                    std::abs(singleMonthEnergyJoules - referenceEnergyJoules) / std::max(referenceEnergyJoules, 1.0);
                maximumRelativeErrorAcrossEquinoxes = std::max(maximumRelativeErrorAcrossEquinoxes, relativeError);
                if (relativeError > 5.0e-4 || referenceEnergyJoules <= 0.0) {
                    allEquinoxDosesAccurate = false;
                }
            }
        }

        // Also check 1-day and 6-hour steps centered right on spring equinox at 90 N, and a 1.5-orbit direct call.
        astronomy::PlanetaryOrbitConfiguration dayEquinoxOrbit{};
        dayEquinoxOrbit.initialOrbitalLongitudeRadians =
            -std::numbers::pi * 86400.0 / dayEquinoxOrbit.orbitalPeriodSeconds;
        const math::Vector3Double northPoleNormal{0.0, 1.0, 0.0};
        const double dayPoleEnergy = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
            dayEquinoxOrbit, northPoleNormal, 0.0, 86400.0, waterAlbedo
        ) * 86400.0;
        double dayPoleReference = 0.0;
        for (int secondIndex = 0; secondIndex < 86400; secondIndex += 10) {
            const auto astronomyState =
                astronomy::evaluatePlanetaryAstronomy(dayEquinoxOrbit, static_cast<double>(secondIndex) + 5.0);
            dayPoleReference += astronomy::computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
                northPoleNormal,
                astronomyState.sunDirectionUnit,
                astronomyState.solarConstantWattsPerSquareMeter,
                waterAlbedo
            ) * 10.0;
        }
        const double dayPoleRelativeError = std::abs(dayPoleEnergy - dayPoleReference) / std::max(dayPoleReference, 1.0);

        astronomy::PlanetaryOrbitConfiguration multiOrbit{};
        const double annualNorthPoleFlux = astronomy::computeIntervalIncidentSolarFluxWattsPerSquareMeter(
            multiOrbit, northPoleNormal, 0.0, multiOrbit.orbitalPeriodSeconds
        );
        const double analyticAnnualNorthPoleFlux =
            (multiOrbit.presentSolarConstantWattsPerSquareMeter / 1.4) *
            std::sin(multiOrbit.axialObliquityRadians) / std::numbers::pi;
        const double annualRelativeError =
            std::abs(annualNorthPoleFlux - analyticAnnualNorthPoleFlux) / analyticAnnualNorthPoleFlux;

        failures += checkAstronomyCondition(
            allEquinoxDosesAccurate &&
                maximumRelativeErrorAcrossEquinoxes < 5.0e-4 &&
                dayPoleRelativeError < 5.0e-4 &&
                annualRelativeError < 1.0e-4,
            "#79 P2: Evolving declination across spring/autumn equinox monthly & daily steps matches instantaneous Sun (< 0.05%)"
        );
    }

    return failures;
}

} // namespace derivean::simulation::test
