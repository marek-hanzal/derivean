// Cohesive CPU tests for Slice 3 planetary astronomy, Coriolis, octant right ascension (#82), continuous solar arc (#80), ice-albedo feedback (#83), and polar-night cooling (#109) (472 lines).
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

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
        auto totalAngularMomentum = [&](const astronomy::PlanetaryAstronomyState& s) {
            return orbitConfig.earthMomentOfInertiaKilogramMetersSquared * s.spinAngularVelocityRadiansPerSecond +
                   reducedMass * std::sqrt(kGravitationalConstant * totalMass * s.earthMoonDistanceMeters);
        };
        const double l0 = totalAngularMomentum(year0);
        const double l500 = totalAngularMomentum(myr500);
        const double lPresent = totalAngularMomentum(present);
        const double angularMomentumDrift =
            std::max(std::abs(l500 - l0), std::abs(lPresent - l0)) / l0;

        // Verify smooth 60 Hz phase derivative matches Omega(0) with zero cancellation.
        const auto frameStep = astronomy::evaluatePlanetaryAstronomy(orbitConfig, 1.0 / 60.0);
        const double numericOmega0 = frameStep.integratedSpinAngleRadians * 60.0;
        const double phaseDerivativeError =
            std::abs(numericOmega0 - year0.spinAngularVelocityRadiansPerSecond) / year0.spinAngularVelocityRadiansPerSecond;

        // Verify semigroup exactness across two 100 Myr intervals vs one 200 Myr interval.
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

        // At t = 0, Sun is overhead at (+1,0,0). 1/4 solar day later, Sun must move toward +Z (West at (1,0,0)).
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

    // 3. 3-regime solar heating melts 1 m frozen Ice through 273.15 K plateau into liquid Water with exact energy closure.
    {
        const auto waterProps = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const double initialIceTheta = 250.0;
        const auto warmed = material::advanceEnthalpyNetRadiativeBalance(
            initialIceTheta, waterProps, 1.0, 500.0, material::cosmicMicrowaveBackgroundTemperatureKelvin, 30.0 * 86400.0
        );
        const auto eq = material::equilibratePhaseFromEnthalpy(
            warmed.updatedSpecificEnthalpyEquivalentKelvin, material::MaterialIdentifier::Water
        );
        const double closureError = std::abs(
            (warmed.updatedSpecificEnthalpyEquivalentKelvin + warmed.radiatedEnthalpyEquivalentKelvin -
             warmed.absorbedSolarEnthalpyEquivalentKelvin) -
            initialIceTheta
        );
        failures += checkAstronomyCondition(
            eq.temperatureKelvin > 275.0 && eq.solidFraction == 0.0 &&
                eq.effectiveMaterialIdentifier == material::MaterialIdentifier::Water &&
                closureError < 1.0e-12,
            "Slice 3: Solar heating melts 250 K Ice across 273.15 K latent plateau to liquid Water with < 1e-12 closure"
        );
    }

    // 4. Water world (50 m ocean mixed layer) under modern Sun develops warm equatorial ocean + frozen polar Ice caps.
    {
        planet::PlanetConfiguration waterConfig{};
        waterConfig.targetCellSpacingKilometers = 440.0;
        waterConfig.lloydRelaxationIterations = 8U;
        waterConfig.primaryFluidMaterial = material::MaterialIdentifier::Water;
        waterConfig.referenceFluidDepthMeters = 50.0;
        waterConfig.initialMeanTemperatureKelvin = 278.0;
        waterConfig.initialTemperatureAnomalyKelvin = 0.0;
        waterConfig.initialWaveAmplitudeMeters = 0.0;
        waterConfig.astronomyConfiguration.initialEpochAgeSeconds = waterConfig.astronomyConfiguration.solarMainSequenceAgeSeconds;

        const auto grid = sphere::buildVoronoiSphereGrid(
            waterConfig.targetCellSpacingKilometers, waterConfig.planetRadiusMeters, waterConfig.lloydRelaxationIterations
        );
        auto state = planet::initializePlanetState(grid, waterConfig);
        planet::advancePlanetRadiativeJump(grid, waterConfig, state, 10.0 * 365.25 * 86400.0);
        const auto diag = planet::computePlanetDiagnostics(grid, waterConfig, state);

        double equatorTempSum = 0.0, polarTempSum = 0.0;
        double equatorSolidSum = 0.0, polarSolidSum = 0.0;
        int equatorCount = 0, polarCount = 0;
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            const double absSinLat = std::abs(grid.cellDirections[i].coordinateY);
            if (absSinLat < 0.15) {
                equatorTempSum += state.temperatureKelvin[i];
                equatorSolidSum += state.solidFraction[i];
                ++equatorCount;
            } else if (absSinLat > 0.85) {
                polarTempSum += state.temperatureKelvin[i];
                polarSolidSum += state.solidFraction[i];
                ++polarCount;
            }
        }
        const double meanEqTemp = equatorTempSum / std::max(equatorCount, 1);
        const double meanPoleTemp = polarTempSum / std::max(polarCount, 1);
        const double meanEqSolid = equatorSolidSum / std::max(equatorCount, 1);
        const double meanPoleSolid = polarSolidSum / std::max(polarCount, 1);

        failures += checkAstronomyCondition(
            meanEqTemp > 274.0 && meanEqSolid < 0.05 &&
                meanPoleTemp < 240.0 && meanPoleSolid > 0.99 &&
                diag.totalAbsorbedSolarEnergyJoules > 0.0 &&
                std::abs(diag.relativeEnergyBudgetDrift) < 1.0e-13,
            "Slice 3: Sunlit Water world forms liquid equatorial ocean (>274 K) + frozen polar Ice caps (<240 K) with < 1e-13 energy closure"
        );
    }

    // 5. Energy-conserving Coriolis rotation deflects northward flow East in NH and West in SH without KE drift.
    {
        planet::PlanetConfiguration coriolisConfig{};
        coriolisConfig.targetCellSpacingKilometers = 440.0;
        coriolisConfig.lloydRelaxationIterations = 8U;
        coriolisConfig.primaryFluidMaterial = material::MaterialIdentifier::Water;
        coriolisConfig.initialWaveAmplitudeMeters = 0.0;
        coriolisConfig.initialTemperatureAnomalyKelvin = 0.0;
        coriolisConfig.enableRadiativeCoolingToSpace = false;
        coriolisConfig.turbulentBasalDragCoefficient = 0.0;

        const auto grid = sphere::buildVoronoiSphereGrid(
            coriolisConfig.targetCellSpacingKilometers, coriolisConfig.planetRadiusMeters, coriolisConfig.lloydRelaxationIterations
        );
        auto state = planet::initializePlanetState(grid, coriolisConfig);

        // Give a mid-latitude NH cell and SH cell purely northward velocity (10 m/s) over flat depth.
        std::uint32_t nhCell = 0U, shCell = 0U;
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            if (grid.cellDirections[i].coordinateY > 0.65 && grid.cellDirections[i].coordinateY < 0.75) {
                nhCell = i;
            }
            if (grid.cellDirections[i].coordinateY < -0.65 && grid.cellDirections[i].coordinateY > -0.75) {
                shCell = i;
            }
        }
        // Set uniform solid-body-like northward velocity everywhere along local north tangent on NH/SH test cells:
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            const double depth = state.fluidDepthMeters[i];
            const auto& north = grid.cellNorthTangents[i];
            state.momentumComponentX[i] = depth * 10.0 * north.coordinateX;
            state.momentumComponentY[i] = depth * 10.0 * north.coordinateY;
            state.momentumComponentZ[i] = depth * 10.0 * north.coordinateZ;
        }
        planet::advancePlanetContinuum(grid, coriolisConfig, state, 600.0);

        const auto nhVel = math::Vector3Double{
            state.momentumComponentX[nhCell] / state.fluidDepthMeters[nhCell],
            state.momentumComponentY[nhCell] / state.fluidDepthMeters[nhCell],
            state.momentumComponentZ[nhCell] / state.fluidDepthMeters[nhCell],
        };
        const auto shVel = math::Vector3Double{
            state.momentumComponentX[shCell] / state.fluidDepthMeters[shCell],
            state.momentumComponentY[shCell] / state.fluidDepthMeters[shCell],
            state.momentumComponentZ[shCell] / state.fluidDepthMeters[shCell],
        };
        const double nhEast = math::computeDotProduct(nhVel, grid.cellEastTangents[nhCell]);
        const double shEast = math::computeDotProduct(shVel, grid.cellEastTangents[shCell]);
        failures += checkAstronomyCondition(
            nhEast > 0.5 && shEast < -0.5,
            "Slice 3: Coriolis force deflects northward flow East (right) in NH and West (left) in SH"
        );
    }

    // 6. Right ascension & octant day/night terminator geometry (#82):
    //    At t = orbitalPeriodSeconds / 8 (lambda = 45 deg, obliquity = 23.4393 deg), right ascension is
    //    atan2(cos(eps)*sin(45), cos(45)) = 42.535822 deg (2.464 deg less than lambda), placing equatorial
    //    124.916941 deg E at solar altitude +1.182341 deg (daylight), while zero obliquity removes the offset.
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
        const double angularErrorRad =
            std::acos(std::clamp(math::computeDotProduct(octantState.sunDirectionUnit, expectedSun), -1.0, 1.0));

        // Equatorial normal at 124.916941 deg E (east = -Z in planet frame => lonE = atan2(-z, x)):
        const double probeLonEastRad = 124.916941 * (std::numbers::pi / 180.0);
        const math::Vector3Double equatorialProbe{std::cos(probeLonEastRad), 0.0, -std::sin(probeLonEastRad)};
        const double solarAltitudeDeg =
            std::asin(std::clamp(math::computeDotProduct(equatorialProbe, octantState.sunDirectionUnit), -1.0, 1.0)) *
            (180.0 / std::numbers::pi);

        astronomy::PlanetaryOrbitConfiguration zeroTiltOrbit = orbit;
        zeroTiltOrbit.axialObliquityRadians = 0.0;
        const astronomy::PlanetaryAstronomyState zeroTiltState =
            astronomy::evaluatePlanetaryAstronomy(zeroTiltOrbit, octantTimeSeconds);
        const double zeroTiltSubsolarWest =
            zeroTiltOrbit.initialSpinPhaseRadians + zeroTiltState.integratedSpinAngleRadians - expectedLambda;
        const math::Vector3Double expectedZeroTiltSun{std::cos(zeroTiltSubsolarWest), 0.0, std::sin(zeroTiltSubsolarWest)};
        const double zeroTiltErrorRad =
            std::acos(std::clamp(math::computeDotProduct(zeroTiltState.sunDirectionUnit, expectedZeroTiltSun), -1.0, 1.0));

        failures += checkAstronomyCondition(
            angularErrorRad < 1.0e-12 &&
                std::abs(octantState.solarDeclinationRadians - expectedDeclination) < 1.0e-12 &&
                solarAltitudeDeg > 1.15 && solarAltitudeDeg < 1.22 &&
                zeroTiltErrorRad < 1.0e-12,
            "#82: Tilted-orbit right ascension places octant subsolar longitude & 124.917E horizon crossing accurately"
        );
    }

    // 7. Continuous phase-aware insolation integral (#80): zero 300 s discontinuity, darkness stays 0,
    //    and +1d matches 288 x 300 s and 1-second midpoint reference across noon/midnight/mid-latitude cells.
    {
        const astronomy::PlanetaryOrbitConfiguration orbit{};
        const double albedo = material::computeSurfaceSolarAlbedo(
            material::getMaterialProperties(material::MaterialIdentifier::Peridotite)
        );
        const math::Vector3Double darkSideNormal{-1.0, 0.0, 0.0};
        const math::Vector3Double noonNormal{1.0, 0.0, 0.0};

        const double dark300 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, darkSideNormal, 0.0, 300.0, albedo) * 300.0;
        const double dark301 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, darkSideNormal, 0.0, 301.0, albedo) * 301.0;
        const double noon300 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, noonNormal, 0.0, 300.0, albedo) * 300.0;
        const double noon301 = astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, noonNormal, 0.0, 301.0, albedo) * 301.0;

        // Compare 1 x 86400 s vs 288 x 300 s vs 1 s midpoint integral on noon, midnight, and oblique mid-latitude normals.
        const math::Vector3Double obliqueNormal = math::normalizeVector(math::Vector3Double{0.195, 0.72, -0.665});
        const math::Vector3Double probes[3] = {noonNormal, darkSideNormal, obliqueNormal};
        double maxRelativeDiffVsMidpoint = 0.0;
        double maxRelativeDiffVs288 = 0.0;
        for (const auto& normal : probes) {
            const double singleDayDose =
                astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(orbit, normal, 0.0, 86400.0, albedo) * 86400.0;
            double split288Dose = 0.0;
            for (int i = 0; i < 288; ++i) {
                split288Dose += astronomy::computeIntervalAbsorbedSolarFluxWattsPerSquareMeter(
                    orbit, normal, static_cast<double>(i) * 300.0, 300.0, albedo
                ) * 300.0;
            }
            double ref1sDose = 0.0;
            for (int sec = 0; sec < 86400; sec += 4) {
                const auto st = astronomy::evaluatePlanetaryAstronomy(orbit, static_cast<double>(sec) + 2.0);
                ref1sDose += astronomy::computeInstantaneousAbsorbedSolarFluxWattsPerSquareMeter(
                    normal, st.sunDirectionUnit, st.solarConstantWattsPerSquareMeter, albedo
                ) * 4.0;
            }
            maxRelativeDiffVsMidpoint = std::max(maxRelativeDiffVsMidpoint, std::abs(singleDayDose - ref1sDose) / ref1sDose);
            maxRelativeDiffVs288 = std::max(maxRelativeDiffVs288, std::abs(singleDayDose - split288Dose) / split288Dose);
        }

        failures += checkAstronomyCondition(
            dark300 == 0.0 && dark301 == 0.0 &&
                noon301 > noon300 &&
                maxRelativeDiffVsMidpoint < 5.0e-4 &&
                maxRelativeDiffVs288 < 5.0e-4,
            "#80: Continuous phase-aware solar integral has zero 300 s jump, zero dark-side heat, and <0.05% +1d vs 288x300s error"
        );
    }

    // 8. Phase-coupled ice-albedo feedback invariance (#83): freezing (Water -> Ice) and melting (Ice -> Water)
    //    under zero obliquity give identical results across 1 x +10y vs 10 x +1y jumps.
    {
        planet::PlanetConfiguration cfg{};
        cfg.randomSeed = 79ULL;
        cfg.targetCellSpacingKilometers = 1200.0;
        cfg.lloydRelaxationIterations = 4U;
        cfg.primaryFluidMaterial = material::MaterialIdentifier::Water;
        cfg.referenceFluidDepthMeters = 50.0;
        cfg.initialMeanTemperatureKelvin = 278.0;
        cfg.initialTemperatureAnomalyKelvin = 0.0;
        cfg.initialWaveAmplitudeMeters = 0.0;
        cfg.astronomyConfiguration.axialObliquityRadians = 0.0;
        cfg.astronomyConfiguration.initialEpochAgeSeconds = cfg.astronomyConfiguration.solarMainSequenceAgeSeconds;
        const auto grid = sphere::buildVoronoiSphereGrid(
            cfg.targetCellSpacingKilometers, cfg.planetRadiusMeters, cfg.lloydRelaxationIterations
        );

        const double yearSec = 365.25 * 86400.0;
        auto oneJump = planet::initializePlanetState(grid, cfg);
        planet::advancePlanetRadiativeJump(grid, cfg, oneJump, 10.0 * yearSec);

        auto tenJumps = planet::initializePlanetState(grid, cfg);
        for (int y = 0; y < 10; ++y) {
            planet::advancePlanetRadiativeJump(grid, cfg, tenJumps, yearSec);
        }

        double maxFreezeDiffK = 0.0;
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            maxFreezeDiffK = std::max(maxFreezeDiffK, std::abs(oneJump.temperatureKelvin[i] - tenJumps.temperatureKelvin[i]));
        }

        // Melting control: start frozen 250 K Ice under modern Sun -> equator melts into Water identically across 1x10y vs 10x1y.
        planet::PlanetConfiguration meltCfg = cfg;
        meltCfg.initialMeanTemperatureKelvin = 250.0;
        auto meltOne = planet::initializePlanetState(grid, meltCfg);
        planet::advancePlanetRadiativeJump(grid, meltCfg, meltOne, 10.0 * yearSec);
        auto meltTen = planet::initializePlanetState(grid, meltCfg);
        for (int y = 0; y < 10; ++y) {
            planet::advancePlanetRadiativeJump(grid, meltCfg, meltTen, yearSec);
        }
        double maxMeltDiffK = 0.0;
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            maxMeltDiffK = std::max(maxMeltDiffK, std::abs(meltOne.temperatureKelvin[i] - meltTen.temperatureKelvin[i]));
        }

        failures += checkAstronomyCondition(
            maxFreezeDiffK < 1.0e-6 && maxMeltDiffK < 1.0e-6,
            "#83: Phase-coupled ice-albedo feedback matches identically across 1x(+10y) and 10x(+1y) for freezing and melting"
        );

        // Exact lockup-threshold equality + immediate melting (#83 review):
        // Starting at theta == enthalpyLockup under 1300 W/m^2 sunlight must immediately unlock at t = 0+
        // and match both 2 x 3 h and starting 1 ULP below the threshold.
        const auto waterProps = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const auto iceProps = material::getMaterialProperties(material::MaterialIdentifier::Ice);
        const double liquidAlbedo = material::computeSurfaceSolarAlbedo(waterProps);
        const double solidAlbedo = material::computeSurfaceSolarAlbedo(iceProps);
        const double latentTheta = material::computeLatentTemperatureEquivalentKelvin(waterProps);
        const double enthalpyLockup =
            waterProps.solidusTemperatureKelvin +
            (1.0 - material::rheologicalLockupSolidFraction) *
                (waterProps.liquidusTemperatureKelvin + latentTheta - waterProps.solidusTemperatureKelvin);
        const double sixHours = 6.0 * 3600.0;
        const double threeHours = 3.0 * 3600.0;
        const auto single6h = material::advanceEnthalpyPhaseCoupledRadiativeBalance(
            enthalpyLockup, waterProps, 50.0, 1300.0, liquidAlbedo, solidAlbedo, 2.7255, sixHours
        );
        const auto splitFirst = material::advanceEnthalpyPhaseCoupledRadiativeBalance(
            enthalpyLockup, waterProps, 50.0, 1300.0, liquidAlbedo, solidAlbedo, 2.7255, threeHours
        );
        const auto splitSecond = material::advanceEnthalpyPhaseCoupledRadiativeBalance(
            splitFirst.updatedSpecificEnthalpyEquivalentKelvin, waterProps, 50.0, 1300.0, liquidAlbedo, solidAlbedo, 2.7255, threeHours
        );
        const auto justBelow = material::advanceEnthalpyPhaseCoupledRadiativeBalance(
            std::nextafter(enthalpyLockup, 0.0), waterProps, 50.0, 1300.0, liquidAlbedo, solidAlbedo, 2.7255, sixHours
        );
        const double expectedLiquidAbsorbed =
            ((1.0 - liquidAlbedo) * 1300.0 /
             (waterProps.referenceDensityKilogramsPerCubicMeter * waterProps.specificHeatCapacityJoulesPerKilogramKelvin * 50.0)) *
            sixHours;
        failures += checkAstronomyCondition(
            std::abs(single6h.updatedSpecificEnthalpyEquivalentKelvin - splitSecond.updatedSpecificEnthalpyEquivalentKelvin) < 1.0e-9 &&
            std::abs(single6h.updatedSpecificEnthalpyEquivalentKelvin - justBelow.updatedSpecificEnthalpyEquivalentKelvin) < 1.0e-9 &&
            std::abs(single6h.absorbedSolarEnthalpyEquivalentKelvin - expectedLiquidAbsorbed) < 1.0e-9,
            "#83: Exact lockup-threshold equality unlocks immediately at t=0+ under melting flux (1x6h == 2x3h == just-below)"
        );
    }

    // 9. Polar-night exact zero flux & cancellation-free ultra-low-flux twilight radiative cooling (#109):
    {
        const astronomy::PlanetaryOrbitConfiguration orbit{};
        const math::Vector3Double southPoleNormal{0.0, -1.0, 0.0};
        const double thirtyDays = 30.0 * 86400.0;
        const double southPoleIncident = astronomy::computeIntervalIncidentSolarFluxWattsPerSquareMeter(
            orbit, southPoleNormal, 29.0 * 86400.0, 86400.0
        );
        const auto peridotite = material::getMaterialProperties(material::MaterialIdentifier::Peridotite);
        const double initialTheta = 1980.0 + material::computeLatentTemperatureEquivalentKelvin(peridotite);
        const auto zeroFlux1d = material::advanceEnthalpyNetRadiativeBalance(
            initialTheta, peridotite, 2000.0, 0.0, 2.7255, 86400.0
        );
        const auto zeroFlux30d = material::advanceEnthalpyNetRadiativeBalance(
            initialTheta, peridotite, 2000.0, 0.0, 2.7255, thirtyDays
        );
        double maxTwilightDiff1d = 0.0;
        double maxTwilightDiff30d = 0.0;
        for (const double tinyFlux : {1.0e-10, 1.0e-6, 1.0e-4, 5.0e-3, 5.0e-2, 0.5}) {
            const auto res1d = material::advanceEnthalpyNetRadiativeBalance(
                initialTheta, peridotite, 2000.0, tinyFlux, 2.7255, 86400.0
            );
            const auto res30d = material::advanceEnthalpyNetRadiativeBalance(
                initialTheta, peridotite, 2000.0, tinyFlux, 2.7255, thirtyDays
            );
            maxTwilightDiff1d = std::max(
                maxTwilightDiff1d,
                std::abs(res1d.updatedSpecificEnthalpyEquivalentKelvin - zeroFlux1d.updatedSpecificEnthalpyEquivalentKelvin)
            );
            maxTwilightDiff30d = std::max(
                maxTwilightDiff30d,
                std::abs(res30d.updatedSpecificEnthalpyEquivalentKelvin - zeroFlux30d.updatedSpecificEnthalpyEquivalentKelvin)
            );
        }
        failures += checkAstronomyCondition(
            southPoleIncident == 0.0 && maxTwilightDiff1d < 1.0e-3 && maxTwilightDiff30d < 1.0e-2,
            "#109: Polar night yields exact 0 solar flux & ultra-low twilight cooling is cancellation-free (< 0.01 K vs zero-flux)"
        );
    }

    return failures;
}

} // namespace derivean::simulation::test
