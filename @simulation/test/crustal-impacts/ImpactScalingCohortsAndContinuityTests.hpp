// Cohesive Phase Core-4 impact physics tests (~560 lines): verifies CEB-27 (Holsapple 1993 K_2/pi_2 reconciliation,
// broken power-law SFD above 100 m, unified ShearViscosity crater relaxation, 100% external bolide mass & KE partition
// on CrustalImpactSurfaceFeedback), K1 (cohort arrival-fluence history keeping fresh synthetic craters at full depth
// after D_old -> 1.0, zero partial-resurfacing F-rewind burial aliasing, BuildImpactCraterSpatialIndex exact 1 - D),
// and K2 (C^1 continuity across 1320 K solidus, 0.50 mobility, 250 km crater diameter, 3.5*H_lith penetration, and
// strictly axisymmetric Melosh 1989 shock attenuation without procedural 4-ray wedges).
#pragma once

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {

inline void checkCoreFourImpactScalingCohortsAndContinuity(int& failures) {
    using namespace derivean::simulation::crustalImpacts;

    const auto bolideSpeciesCatalog = resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double modernEpochSeconds = 4.568e9 * chronology::secondsPerJulianYear;
    constexpr double planetRadiusMeters = earthReferenceRadiusMeters;

    const auto makeBolide = [&](double impactTimeSeconds, const core::Vector3Double& direction, double diameterMeters,
                                double speedMetersPerSecond, double densityKilogramsPerCubicMeter,
                                std::uint8_t speciesKey) noexcept {
        const double radiusMeters = 0.5 * diameterMeters;
        const double massKilograms =
            (4.0 / 3.0) * std::numbers::pi * radiusMeters * radiusMeters * radiusMeters * densityKilogramsPerCubicMeter;
        return PhysicalBolideImpactEvent{
            .impactTimeSeconds = impactTimeSeconds,
            .impactDirectionUnit = direction,
            .projectileMassKilograms = massKilograms,
            .projectileDensityKilogramsPerCubicMeter = densityKilogramsPerCubicMeter,
            .projectileSpeciesKey = speciesKey,
            .impactSpeedMetersPerSecond = speedMetersPerSecond,
            .impactAngleRadians = 0.5 * std::numbers::pi,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = 0.5 * massKilograms * speedMetersPerSecond * speedMetersPerSecond,
        };
    };

    // 1. CEB-27a: Holsapple (1993) radius-based pi_2 = g*a/v^2 paired consistently with Table 1 K_2 = 1.0.
    {
        const LocalImpactTargetProperties rockTarget{
            .surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
            .escapeVelocityMetersPerSecond = 11'186.0,
            .planetRadiusMeters = planetRadiusMeters,
            .targetDensityKilogramsPerCubicMeter = 2950.0,
            .surfaceSkinTemperatureKelvin = 290.0,
            .structuralSolidusTemperatureKelvin = 1320.0,
            .structuralLiquidusTemperatureKelvin = 1520.0,
            .targetCohesionPascals = 2.0e7,
        };
        const PhysicalBolideImpactEvent strengthRegimeBolide =
            makeBolide(0.0, {0.0, 1.0, 0.0}, 1.0, 18'000.0, 2950.0, bolideSpeciesCatalog.silicateChondriticSpeciesKey);
        const BolideImpactSurfaceResponse strengthResponse =
            computeBolideImpactResponse(strengthRegimeBolide, rockTarget);
        const double radiusBasedPiTwo =
            (earthReferenceSurfaceGravityMetersPerSecondSquared * 0.5) / (18'000.0 * 18'000.0);
        const double piThree = 2.0e7 / (2950.0 * 18'000.0 * 18'000.0);
        const double expectedStrengthTransientMeters =
            piGroupTransientDiameterCoefficient * 1.0 *
            std::pow(radiusBasedPiTwo + std::pow(piThree, 0.5 * (2.0 + piGroupCouplingExponentMu)),
                     -piGroupGravityExponentBeta);
        const double strengthRelativeError =
            std::abs(strengthResponse.transientCraterDiameterMeters - expectedStrengthTransientMeters) /
            expectedStrengthTransientMeters;

        const PhysicalBolideImpactEvent gravityRegimeBolide = makeBolide(
            0.0, {0.0, 1.0, 0.0}, 10'000.0, 20'000.0, 3300.0, bolideSpeciesCatalog.silicateChondriticSpeciesKey);
        const BolideImpactSurfaceResponse gravityResponse =
            computeBolideImpactResponse(gravityRegimeBolide, rockTarget);
        const double collinsEquationTwentyOneMeters =
            1.161 * std::cbrt(3300.0 / 2950.0) * std::pow(10'000.0, 0.78) * std::pow(20'000.0, 0.44) *
            std::pow(earthReferenceSurfaceGravityMetersPerSecondSquared, -0.22);
        const double gravityRelativeError =
            std::abs(gravityResponse.transientCraterDiameterMeters - collinsEquationTwentyOneMeters) /
            collinsEquationTwentyOneMeters;

        requireSimulationCondition(
            failures, strengthRelativeError < 1.0e-12 && gravityRelativeError < 2.0e-3,
            "CEB-27: Holsapple (1993) radius-based pi_2 + K_2 = 1.0 matches exact strength scaling and Collins Eq. 21");
    }

    // 2. CEB-27b: Continuous broken power-law SFD (exact Brown 2002 <= 100 m; Stuart & Binzel 2004 / Neukum 2001
    //    slope 2.08 across 100 m..30 km fixing the 17x 10 km deficit; exact integral & inverse CDF).
    {
        const double brownTenMeterExpected =
            brownModernEarthCumulativeRateAtOneMeterPerYear * std::pow(10.0, -bolideDiameterCumulativeSlope) -
            brownModernEarthCumulativeRateAtOneMeterPerYear * std::pow(50.0, -bolideDiameterCumulativeSlope);
        const double tenToFiftyModernPerYear = integrateExpectedProjectileImpactCount(
            10.0, 50.0, modernEpochSeconds, modernEpochSeconds + chronology::secondsPerJulianYear, planetRadiusMeters);
        const double brownMatchError =
            std::abs(tenToFiftyModernPerYear - brownTenMeterExpected) / brownTenMeterExpected;

        const double modernTenKilometerPerHundredMegayears = integrateExpectedProjectileImpactCount(
            10'000.0, 1.0e9, modernEpochSeconds, modernEpochSeconds + 100.0 * oneMegayearSeconds, planetRadiusMeters);
        const double modernOneKilometerPerMegayear = integrateExpectedProjectileImpactCount(
            1'000.0, 1.0e9, modernEpochSeconds, modernEpochSeconds + oneMegayearSeconds, planetRadiusMeters);

        // Numerical midpoint quadrature across the 100 m break [20 m, 500 m] must match analytical integral.
        constexpr int quadratureBins = 4000;
        const double stepDiameter = (500.0 - 20.0) / static_cast<double>(quadratureBins);
        double integratedDifferentialPerSecond = 0.0;
        for (int bin = 0; bin < quadratureBins; ++bin) {
            const double midpointDiameter = 20.0 + (static_cast<double>(bin) + 0.5) * stepDiameter;
            integratedDifferentialPerSecond += evaluateProjectileDifferentialFluxPerMeterPerSecond(
                                                   midpointDiameter, modernEpochSeconds, planetRadiusMeters) *
                                               stepDiameter;
        }
        const double analyticalCrossBreakPerYear = integrateExpectedProjectileImpactCount(
            20.0, 500.0, modernEpochSeconds, modernEpochSeconds + chronology::secondsPerJulianYear, planetRadiusMeters);
        const double quadratureCrossBreakPerYear = integratedDifferentialPerSecond * chronology::secondsPerJulianYear;
        const double crossBreakRelativeError =
            std::abs(quadratureCrossBreakPerYear - analyticalCrossBreakPerYear) / analyticalCrossBreakPerYear;

        const double sampledMinimum = sampleUnifiedProjectileDiameterMeters(0.0, 10.0, 5'000.0);
        const double sampledMidpoint = sampleUnifiedProjectileDiameterMeters(0.5, 10.0, 5'000.0);
        const double sampledMaximum = sampleUnifiedProjectileDiameterMeters(1.0, 10.0, 5'000.0);
        const double cumulativeDistributionAtMidpoint =
            integrateExpectedProjectileImpactCount(10.0, sampledMidpoint, modernEpochSeconds,
                                                   modernEpochSeconds + chronology::secondsPerJulianYear,
                                                   planetRadiusMeters) /
            integrateExpectedProjectileImpactCount(10.0, 5'000.0, modernEpochSeconds,
                                                   modernEpochSeconds + chronology::secondsPerJulianYear,
                                                   planetRadiusMeters);

        requireSimulationCondition(
            failures,
            brownMatchError < 1.0e-6 && modernTenKilometerPerHundredMegayears > 0.85 &&
                modernTenKilometerPerHundredMegayears < 1.25 && modernOneKilometerPerMegayear > 0.9 &&
                modernOneKilometerPerMegayear < 1.8 && crossBreakRelativeError < 1.0e-3 &&
                std::abs(sampledMinimum - 10.0) < 1.0e-9 && std::abs(sampledMaximum - 5'000.0) < 1.0e-6 &&
                std::abs(cumulativeDistributionAtMidpoint - 0.5) < 1.0e-6,
            "CEB-27: Broken power-law SFD keeps exact Brown (2002) <= 100 m, yields ~1/98 Myr at 10 km, and has exact "
            "differential integral & inverse CDF across the 100 m break");
    }

    // 3. CEB-27c & CEB-27d: Unified ShearViscosity EOS crater relaxation & 100% bolide mass/KE feedback partition.
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Core-4 impact tests acquire L=4 Voronoi sphere grid");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const std::vector<float> coldSkins(cellCount, 290.0F);
    const std::vector<double> solidus(cellCount, 1320.0);
    const std::vector<double> liquidus(cellCount, 1520.0);
    const std::vector<double> gravity(cellCount, earthReferenceSurfaceGravityMetersPerSecondSquared);
    const std::vector<double> basaltDensity(cellCount, 2950.0);
    const std::vector<double> specificHeat(cellCount, 1250.0);
    const std::vector<double> latentHeat(cellCount, 5.5e5);
    const std::vector<double> rockCohesion(cellCount, 2.0e7);
    const std::vector<double> lithosphereFortyKilometers(cellCount, 40'000.0);
    const std::vector<double> zeroMobility(cellCount, 0.0);
    const std::vector<float> zeroFloats(cellCount, 0.0F);

    {
        const double basaltRelaxationViscosity =
            computeCrustalRelaxationViscosityPascalSeconds(2950.0, 0.5e9, 1300.0, 1320.0, 1520.0, 0.0);
        const double directEquationOfStateViscosity = rheology::computeEffectiveShearViscosityFromEquationOfState(
            thermodynamics::basaltEquationOfState, 0.5e9, 1300.0, 0.0);
        const double felsicRelaxationViscosity =
            computeCrustalRelaxationViscosityPascalSeconds(2680.0, 0.5e9, 1000.0, 1120.0, 1320.0, 0.0);
        const double basaltAtThousandKelvinViscosity =
            computeCrustalRelaxationViscosityPascalSeconds(2950.0, 0.5e9, 1000.0, 1320.0, 1520.0, 0.0);
        const double viscosityRelativeError =
            std::abs(basaltRelaxationViscosity - directEquationOfStateViscosity) / directEquationOfStateViscosity;

        // Test low-escape body (v_esc = 2,380 m/s) so both accreted AND escaped mass/KE channels are non-zero.
        const PhysicalBolideImpactEvent trackedBolide =
            makeBolide(500.0, surfaceGrid.cellDirections[0U], 6'000.0, 18'000.0,
                       bolideSpeciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
                       bolideSpeciesCatalog.silicateChondriticSpeciesKey);
        ImpactCraterCatalog feedbackCatalog{};
        feedbackCatalog.bombardmentSeed = 0xAA11BB22CC33DD44ULL;
        CrustalImpactEvolutionInputs feedbackInputs{
            .planetRadiusMeters = planetRadiusMeters,
            .stepDurationSeconds = oneMegayearSeconds,
            .escapeVelocityMetersPerSecond = 2'380.0,
            .bolideSpeciesCatalog = bolideSpeciesCatalog,
            .surfaceSkinTemperatureKelvin = coldSkins,
            .structuralCrustSolidusTemperatureKelvin = solidus,
            .structuralCrustLiquidusTemperatureKelvin = liquidus,
            .surfaceGravityMetersPerSecondSquared = gravity,
            .targetRockDensityKilogramsPerCubicMeter = basaltDensity,
            .targetSpecificHeatJoulesPerKilogramKelvin = specificHeat,
            .targetLatentHeatJoulesPerKilogram = latentHeat,
            .targetCohesionPascals = rockCohesion,
            .lithosphereThicknessMeters = lithosphereFortyKilometers,
            .surfaceFluidMobilityFactors = zeroMobility,
            .plateVelocityEastMetersPerSecond = zeroFloats,
            .plateVelocityNorthMetersPerSecond = zeroFloats,
            .strainRateInvariantPerSecond = zeroFloats,
            .plasticDamage = zeroFloats,
            .stepDepositedSurfaceFluidThicknessMeters = zeroFloats,
            .explicitInjectedBolides = std::span{&trackedBolide, 1U},
            .enableBackgroundBolideFlux = false,
        };
        CrustalImpactSurfaceFeedback surfaceFeedback{};
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, feedbackInputs, feedbackCatalog, &surfaceFeedback));

        const double totalAccountedMass =
            surfaceFeedback.deliveredImpactorMassKilograms + surfaceFeedback.escapedImpactorMassKilograms;
        const double totalThermalPartition =
            surfaceFeedback.deliveredImpactMeltEnthalpyJoules + surfaceFeedback.deliveredResidualShockHeatEnergyJoules;
        const double totalKineticPartition =
            surfaceFeedback.deliveredShockThermalEnergyJoules + surfaceFeedback.deliveredSeismicRadiatedEnergyJoules +
            surfaceFeedback.deliveredEjectaAndExcavationEnergyJoules + surfaceFeedback.escapedEjectaKineticEnergyJoules;
        const double massError = std::abs(totalAccountedMass - trackedBolide.projectileMassKilograms) /
                                 trackedBolide.projectileMassKilograms;
        const double thermalError =
            std::abs(totalThermalPartition - surfaceFeedback.deliveredShockThermalEnergyJoules) /
            std::max(surfaceFeedback.deliveredShockThermalEnergyJoules, 1.0);
        const double kineticError =
            std::abs(totalKineticPartition - trackedBolide.kineticEnergyJoules) / trackedBolide.kineticEnergyJoules;

        requireSimulationCondition(
            failures,
            viscosityRelativeError < 1.0e-12 && felsicRelaxationViscosity < basaltAtThousandKelvinViscosity &&
                surfaceFeedback.escapedImpactorMassKilograms > 0.0 &&
                surfaceFeedback.deliveredSeismicRadiatedEnergyJoules > 0.0 &&
                surfaceFeedback.deliveredEjectaAndExcavationEnergyJoules > 0.0 && massError < 1.0e-12 &&
                thermalError < 1.0e-12 && kineticError < 1.0e-12,
            "CEB-27: Crater relaxation uses authoritative ShearViscosity EOS and CrustalImpactSurfaceFeedback accounts "
            "100% of impactor mass and kinetic-energy partition (< 1e-12)");
    }

    // 4. K1: Fresh synthetic craters retain full physical depth after heavy prior bombardment & D_old -> 1.0 (even at
    //    17 Myr fluence >> F_sat), partial resurfacing never rewinds F or aliases old burial, full resurfacing resets
    //    generation & degradation, double burial stays exact, and BuildImpactCraterSpatialIndex uses exact 1 - D.
    {
        CrustalImpactEvolutionInputs baseEvolutionInputs{
            .planetRadiusMeters = planetRadiusMeters,
            .stepDurationSeconds = oneMegayearSeconds,
            .escapeVelocityMetersPerSecond = 11'186.0,
            .bolideSpeciesCatalog = bolideSpeciesCatalog,
            .surfaceSkinTemperatureKelvin = coldSkins,
            .structuralCrustSolidusTemperatureKelvin = solidus,
            .structuralCrustLiquidusTemperatureKelvin = liquidus,
            .surfaceGravityMetersPerSecondSquared = gravity,
            .targetRockDensityKilogramsPerCubicMeter = basaltDensity,
            .targetSpecificHeatJoulesPerKilogramKelvin = specificHeat,
            .targetLatentHeatJoulesPerKilogram = latentHeat,
            .targetCohesionPascals = rockCohesion,
            .lithosphereThicknessMeters = lithosphereFortyKilometers,
            .surfaceFluidMobilityFactors = zeroMobility,
            .plateVelocityEastMetersPerSecond = zeroFloats,
            .plateVelocityNorthMetersPerSecond = zeroFloats,
            .strainRateInvariantPerSecond = zeroFloats,
            .plasticDamage = zeroFloats,
            .stepDepositedSurfaceFluidThicknessMeters = zeroFloats,
            .enableBackgroundBolideFlux = true,
        };

        // (a) 17 Myr bombardment + heavy tectonic strain driving old crust D_old -> 1.0, followed by 1 Myr calm
        // impacts.
        ImpactCraterCatalog saturatedCatalog{};
        saturatedCatalog.bombardmentSeed = 0x1020304050607080ULL;
        saturatedCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        const std::vector<float> highStrain(cellCount, 5.0e-14F);
        const std::vector<float> highDamage(cellCount, 0.90F);
        CrustalImpactEvolutionInputs earlyDeformingInputs = baseEvolutionInputs;
        earlyDeformingInputs.stepDurationSeconds = 17.0 * oneMegayearSeconds;
        earlyDeformingInputs.strainRateInvariantPerSecond = highStrain;
        earlyDeformingInputs.plasticDamage = highDamage;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, earlyDeformingInputs, saturatedCatalog));

        const double saturatedFluenceAfterSeventeenMegayears =
            static_cast<double>(saturatedCatalog.cellImpactFluencePerSquareKilometer[0U]);
        const double oldArrivalDegradation =
            evaluateDegradationForArrivalFluence(saturatedCatalog, 0U, 0.5 * saturatedFluenceAfterSeventeenMegayears);

        CrustalImpactEvolutionInputs calmPostStrainInputs = baseEvolutionInputs;
        calmPostStrainInputs.stepDurationSeconds = oneMegayearSeconds;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, calmPostStrainInputs, saturatedCatalog));
        const double fluenceAfterCalmStep =
            static_cast<double>(saturatedCatalog.cellImpactFluencePerSquareKilometer[0U]);
        const double newArrivalDegradation = evaluateDegradationForArrivalFluence(
            saturatedCatalog, 0U, 0.5 * (saturatedFluenceAfterSeventeenMegayears + fluenceAfterCalmStep));

        // Verify a 1 km synthetic crater born in the calm cohort has exact full fresh depth (-151.485 m) AND
        // end-to-end mesoscale catalog sampling (macroCraters stripped) shows substantial fresh crater relief!
        const ImpactCraterRecord freshOneKilometerCrater = synthesizeMesoscaleCraterRecord(
            surfaceGrid.cellDirections[0U], 1'000.0, earthReferenceSurfaceGravityMetersPerSecondSquared, 0.0,
            newArrivalDegradation, 0U);
        const double freshOneKilometerCenterMeters =
            evaluateImpactCraterProfile(freshOneKilometerCrater, 0.0).elevationDeltaMeters;

        saturatedCatalog.macroCraters.clear();
        const auto mesoscaleSpatialIndex =
            buildImpactCraterSpatialIndex(surfaceGrid, planetRadiusMeters, saturatedCatalog);
        double deepestMesoscaleFloorMeters = 0.0;
        for (std::uint32_t probeIndex = 0U; probeIndex < std::min<std::uint32_t>(cellCount, 256U); ++probeIndex) {
            const auto sample =
                evaluateImpactCraterCatalogAtDirection(surfaceGrid, saturatedCatalog, mesoscaleSpatialIndex,
                                                       surfaceGrid.cellDirections[probeIndex], probeIndex);
            deepestMesoscaleFloorMeters = std::min(deepestMesoscaleFloorMeters, sample.elevationDeltaMeters);
        }

        // (b) Astra K1 counterexample #1: strain -> 100% full resurfacing -> new bombardment yields fresh generation
        //     with D = 0 and full -151.485 m center depth.
        ImpactCraterCatalog fullResetCatalog{};
        fullResetCatalog.bombardmentSeed = 0x2030405060708090ULL;
        fullResetCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        CrustalImpactEvolutionInputs strainStep = baseEvolutionInputs;
        strainStep.strainRateInvariantPerSecond = highStrain;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, strainStep, fullResetCatalog));
        std::vector<float> completeResurface(cellCount, 1.0F);
        CrustalImpactEvolutionInputs fullResurfaceStep = baseEvolutionInputs;
        fullResurfaceStep.stepSeafloorCreationFraction = completeResurface;
        fullResurfaceStep.enableBackgroundBolideFlux = false;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, fullResurfaceStep, fullResetCatalog));
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, baseEvolutionInputs, fullResetCatalog));
        const double postFullResetDegradation = evaluateDegradationForArrivalFluence(
            fullResetCatalog, 0U, 0.5 * static_cast<double>(fullResetCatalog.cellImpactFluencePerSquareKilometer[0U]));
        const bool fullResetClean = fullResetCatalog.cellSurfaceGenerationId[0U] == 2U &&
                                    fullResetCatalog.cellImpactDegradation[0U] == 0.0F &&
                                    postFullResetDegradation == 0.0;

        // (c) Astra K1 counterexample #2: F = 1.0 with [0.8, 1.0] 120 m burial + 30% partial resurfacing NEVER rewinds
        //     F and gives 0.0 m burial to newly arriving craters, while double burial preserves both episodes cleanly.
        ImpactCraterCatalog partialResurfaceCatalog{};
        partialResurfaceCatalog.bombardmentSeed = 0x30405060708090A0ULL;
        partialResurfaceCatalog.referenceGravityMetersPerSecondSquared =
            earthReferenceSurfaceGravityMetersPerSecondSquared;
        partialResurfaceCatalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 1.0F);
        partialResurfaceCatalog.cellImpactBurialDepthMeters.assign(cellCount, 120.0F);
        partialResurfaceCatalog.cellImpactBurialFluenceFloor.assign(cellCount, 0.8F);
        partialResurfaceCatalog.cellImpactBurialFluenceCeiling.assign(cellCount, 1.0F);
        partialResurfaceCatalog.cellImpactDegradation.assign(cellCount, 0.0F);
        std::vector<float> thirtyPercentResurface(cellCount, 0.30F);
        CrustalImpactEvolutionInputs partialResurfaceInputs = baseEvolutionInputs;
        partialResurfaceInputs.stepSubductedCrustFraction = thirtyPercentResurface;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, partialResurfaceInputs, partialResurfaceCatalog));
        const double fluenceAfterPartialResurface =
            static_cast<double>(partialResurfaceCatalog.cellImpactFluencePerSquareKilometer[0U]);
        const double newCraterBurialAfterPartialResurface = evaluateBurialFillForArrivalFluence(
            partialResurfaceCatalog, 0U, 0.5 * (1.0 + fluenceAfterPartialResurface));
        const double oldCraterBurialAfterPartialResurface =
            evaluateBurialFillForArrivalFluence(partialResurfaceCatalog, 0U, 0.5);

        // Double burial episode: 100 m over step 1, calm step 2, 200 m over step 3, calm step 4.
        ImpactCraterCatalog doubleBurialCatalog{};
        doubleBurialCatalog.bombardmentSeed = 0x405060708090A0B0ULL;
        doubleBurialCatalog.referenceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, baseEvolutionInputs, doubleBurialCatalog));
        const double fluenceEpisodeZero =
            static_cast<double>(doubleBurialCatalog.cellImpactFluencePerSquareKilometer[0U]);
        std::vector<float> firstLavaMeters(cellCount, 100.0F);
        CrustalImpactEvolutionInputs firstBurialInputs = baseEvolutionInputs;
        firstBurialInputs.stepDepositedSurfaceFluidThicknessMeters = firstLavaMeters;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, firstBurialInputs, doubleBurialCatalog));
        const double fluenceAfterFirstBurial =
            static_cast<double>(doubleBurialCatalog.cellImpactFluencePerSquareKilometer[0U]);
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, baseEvolutionInputs, doubleBurialCatalog));
        const double fluenceBetweenBurials =
            static_cast<double>(doubleBurialCatalog.cellImpactFluencePerSquareKilometer[0U]);
        std::vector<float> secondLavaMeters(cellCount, 200.0F);
        CrustalImpactEvolutionInputs secondBurialInputs = baseEvolutionInputs;
        secondBurialInputs.stepDepositedSurfaceFluidThicknessMeters = secondLavaMeters;
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, secondBurialInputs, doubleBurialCatalog));
        const double fluenceAfterSecondBurial =
            static_cast<double>(doubleBurialCatalog.cellImpactFluencePerSquareKilometer[0U]);
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, baseEvolutionInputs, doubleBurialCatalog));
        const double fluenceFinal = static_cast<double>(doubleBurialCatalog.cellImpactFluencePerSquareKilometer[0U]);
        const double burialOldest =
            evaluateBurialFillForArrivalFluence(doubleBurialCatalog, 0U, 0.5 * fluenceEpisodeZero);
        const double burialMiddle = evaluateBurialFillForArrivalFluence(
            doubleBurialCatalog, 0U, 0.5 * (fluenceAfterFirstBurial + fluenceBetweenBurials));
        const double burialNewest = evaluateBurialFillForArrivalFluence(
            doubleBurialCatalog, 0U, 0.5 * (fluenceAfterSecondBurial + fluenceFinal));
        const bool doubleBurialExact =
            std::abs(burialOldest - 300.0) < 1.0e-3 && std::abs(burialMiddle - 200.0) < 1.0e-3 && burialNewest == 0.0;

        // (d) BuildImpactCraterSpatialIndex uses exact (1 - D) with zero 0.15 phantom floor.
        ImpactCraterCatalog spatialIndexCatalog{};
        spatialIndexCatalog.bombardmentSeed = 0x5060708090A0B0C0ULL;
        const auto freshDimensions =
            computeVolumeConservingCraterDimensions(20'000.0, earthReferenceSurfaceGravityMetersPerSecondSquared);
        ImpactCraterRecord deadCrater{
            .centerDirectionX = static_cast<float>(surfaceGrid.cellDirections[0U].coordinateX),
            .centerDirectionY = static_cast<float>(surfaceGrid.cellDirections[0U].coordinateY),
            .centerDirectionZ = static_cast<float>(surfaceGrid.cellDirections[0U].coordinateZ),
            .rimRadiusMeters = static_cast<float>(freshDimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(freshDimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(freshDimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(freshDimensions.centralUpliftHeightMeters),
            .degradationFraction = 1.0F,
            .complexityBlend = static_cast<float>(freshDimensions.complexityBlend),
            .hostCellIndex = 0U,
        };
        static_cast<void>(spatialIndexCatalog.macroCraters.append(deadCrater));
        const auto deadSpatialIndex =
            buildImpactCraterSpatialIndex(surfaceGrid, planetRadiusMeters, spatialIndexCatalog);
        const bool spatialIndexExcludesDeadCrater =
            !deadSpatialIndex.hasAnyActiveCraters && deadSpatialIndex.macroIndicesByCell.empty();

        requireSimulationCondition(
            failures,
            oldArrivalDegradation > 0.99 && newArrivalDegradation < 1.0e-6 &&
                std::abs(freshOneKilometerCenterMeters - (-151.485)) < 0.25 && deepestMesoscaleFloorMeters < -10.0 &&
                fullResetClean && fluenceAfterPartialResurface > 1.0 && newCraterBurialAfterPartialResurface == 0.0 &&
                std::abs(oldCraterBurialAfterPartialResurface - 120.0) < 1.0e-3 && doubleBurialExact &&
                spatialIndexExcludesDeadCrater,
            "K1: Fresh synthetic craters retain full depth after 17 Myr D_old -> 1.0 saturation, partial resurfacing "
            "never rewinds F or aliases old burial, double burial is exact, and spatial index uses exact 1 - D");
    }

    // 5. K2: Smooth C^1 continuity across 1320 K solidus, 0.50 mobility, 250 km diameter, 3.5*H_lith penetration,
    //    and strictly axisymmetric Melosh (1989) shock attenuation (zero procedural 4-ray wedges).
    {
        const PhysicalBolideImpactEvent sixKilometerBolide = makeBolide(
            100.0, {0.0, 1.0, 0.0}, 6'000.0, 20'000.0, 3300.0, bolideSpeciesCatalog.silicateChondriticSpeciesKey);
        const auto evaluateAtTemperatureAndMobility = [&](double skinKelvin, double mobility) noexcept {
            LocalImpactTargetProperties target{
                .surfaceGravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared,
                .escapeVelocityMetersPerSecond = 11'186.0,
                .planetRadiusMeters = planetRadiusMeters,
                .targetDensityKilogramsPerCubicMeter = 2950.0,
                .surfaceSkinTemperatureKelvin = skinKelvin,
                .structuralSolidusTemperatureKelvin = 1320.0,
                .structuralLiquidusTemperatureKelvin = 1520.0,
                .targetSpecificHeatJoulesPerKilogramKelvin = 1250.0,
                .targetLatentHeatJoulesPerKilogram = 5.5e5,
                .targetCohesionPascals = 2.0e7,
                .lithosphereThicknessMeters = 45'000.0,
                .surfaceFluidMobilityFactor = mobility,
            };
            return computeBolideImpactResponse(sixKilometerBolide, target);
        };

        // Temperature sweep across 1319..1321 K (zero cliff at 1320 K) and full liquidus taper to 0 at 1520 K.
        const auto responseAt1319 = evaluateAtTemperatureAndMobility(1319.0, 0.0);
        const auto responseAt1320 = evaluateAtTemperatureAndMobility(1320.0, 0.0);
        const auto responseAt1321 = evaluateAtTemperatureAndMobility(1321.0, 0.0);
        const auto responseAt1420 = evaluateAtTemperatureAndMobility(1420.0, 0.0);
        const auto responseAt1520 = evaluateAtTemperatureAndMobility(1520.0, 0.0);
        const bool temperatureSmooth =
            std::abs(responseAt1320.finalRimDiameterMeters - responseAt1319.finalRimDiameterMeters) < 1.0e-6 &&
            std::abs(responseAt1321.finalRimDiameterMeters - responseAt1320.finalRimDiameterMeters) <
                0.005 * responseAt1320.finalRimDiameterMeters &&
            responseAt1420.finalRimDiameterMeters > 0.45 * responseAt1320.finalRimDiameterMeters &&
            responseAt1420.finalRimDiameterMeters < 0.55 * responseAt1320.finalRimDiameterMeters &&
            responseAt1520.finalRimDiameterMeters == 0.0;

        // Mobility sweep across 0.49..0.51 (zero cliff at 0.50; smooth across [0.25, 0.75]).
        const auto responseMobility049 = evaluateAtTemperatureAndMobility(1200.0, 0.49);
        const auto responseMobility050 = evaluateAtTemperatureAndMobility(1200.0, 0.50);
        const auto responseMobility051 = evaluateAtTemperatureAndMobility(1200.0, 0.51);
        const auto responseMobility075 = evaluateAtTemperatureAndMobility(1200.0, 0.75);
        const bool mobilitySmooth =
            responseMobility049.finalRimDiameterMeters > responseMobility050.finalRimDiameterMeters &&
            responseMobility050.finalRimDiameterMeters > responseMobility051.finalRimDiameterMeters &&
            std::abs(responseMobility049.finalRimDiameterMeters - responseMobility051.finalRimDiameterMeters) <
                0.08 * responseAt1320.finalRimDiameterMeters &&
            responseMobility075.finalRimDiameterMeters == 0.0;

        // Short skin excursion to 1320.5 K does NOT instantaneously wipe a pre-existing macro crater catalog.
        ImpactCraterCatalog excursionCatalog{};
        excursionCatalog.bombardmentSeed = 0x60708090A0B0C0D0ULL;
        const auto craterDimensions =
            computeVolumeConservingCraterDimensions(30'000.0, earthReferenceSurfaceGravityMetersPerSecondSquared);
        static_cast<void>(excursionCatalog.macroCraters.append(ImpactCraterRecord{
            .centerDirectionX = static_cast<float>(surfaceGrid.cellDirections[0U].coordinateX),
            .centerDirectionY = static_cast<float>(surfaceGrid.cellDirections[0U].coordinateY),
            .centerDirectionZ = static_cast<float>(surfaceGrid.cellDirections[0U].coordinateZ),
            .rimRadiusMeters = static_cast<float>(craterDimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(craterDimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(craterDimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(craterDimensions.centralUpliftHeightMeters),
            .complexityBlend = static_cast<float>(craterDimensions.complexityBlend),
            .hostCellIndex = 0U,
        }));
        const std::vector<float> warmSkinExcursion(cellCount, 1320.5F);
        CrustalImpactEvolutionInputs excursionInputs{
            .planetRadiusMeters = planetRadiusMeters,
            .stepDurationSeconds = 100.0 * chronology::secondsPerJulianYear,
            .escapeVelocityMetersPerSecond = 11'186.0,
            .bolideSpeciesCatalog = bolideSpeciesCatalog,
            .surfaceSkinTemperatureKelvin = warmSkinExcursion,
            .structuralCrustSolidusTemperatureKelvin = solidus,
            .structuralCrustLiquidusTemperatureKelvin = liquidus,
            .surfaceGravityMetersPerSecondSquared = gravity,
            .targetRockDensityKilogramsPerCubicMeter = basaltDensity,
            .lithosphereThicknessMeters = lithosphereFortyKilometers,
            .surfaceFluidMobilityFactors = zeroMobility,
            .plateVelocityEastMetersPerSecond = zeroFloats,
            .plateVelocityNorthMetersPerSecond = zeroFloats,
            .strainRateInvariantPerSecond = zeroFloats,
            .plasticDamage = zeroFloats,
            .stepDepositedSurfaceFluidThicknessMeters = zeroFloats,
            .enableBackgroundBolideFlux = false,
        };
        static_cast<void>(evolveCrustalImpacts(surfaceGrid, excursionInputs, excursionCatalog));
        const bool shortExcursionPreservesCrater = excursionCatalog.macroCraters.size() == 1U;

        // Smooth C^1 plate-cracking onset across D = 379..381 km and penetration = 0.99..1.01, real Byerlee yield
        // stress (~250 MPa) shrinking outer shock damage relative to 20 MPa surface cohesion, and zero azimuthal
        // cookie-cutter wedges across 36 azimuths.
        const double damageAt379 =
            evaluateGiantImpactCookieCrackDamage(0.0, 0.0, 189'500.0, 30'000.0, 2.0e11, 2.0e7, 12345ULL, 1.8, 1.0);
        const double damageAt380 =
            evaluateGiantImpactCookieCrackDamage(0.0, 0.0, 190'000.0, 30'000.0, 2.0e11, 2.0e7, 12345ULL, 1.8, 1.0);
        const double damageAt381 =
            evaluateGiantImpactCookieCrackDamage(0.0, 0.0, 190'500.0, 30'000.0, 2.0e11, 2.0e7, 12345ULL, 1.8, 1.0);
        const double damageAt500 =
            evaluateGiantImpactCookieCrackDamage(0.0, 0.0, 250'000.0, 34'000.0, 2.0e11, 2.0e7, 12345ULL, 1.8, 1.0);
        const double damageAtPenetration099 =
            evaluateGiantImpactCookieCrackDamage(0.0, 0.0, 250'000.0, 34'000.0, 2.0e11, 2.0e7, 12345ULL, 0.99, 1.0);
        const double damageAtPenetration101 =
            evaluateGiantImpactCookieCrackDamage(0.0, 0.0, 250'000.0, 34'000.0, 2.0e11, 2.0e7, 12345ULL, 1.01, 1.0);
        const double rimDamageSurfaceCohesion = evaluateGiantImpactCookieCrackDamage(
            250'000.0, 0.0, 250'000.0, 34'000.0, 2.0e11, 2.0e7, 12345ULL, 1.8, 1.0);
        const double rimDamageByerleeLithosphere = evaluateGiantImpactCookieCrackDamage(
            250'000.0, 0.0, 250'000.0, 34'000.0, 2.0e11, 2.5e8, 12345ULL, 1.8, 1.0);

        double maximumAzimuthalSpread = 0.0;
        for (const double probeRadiusMultiple : {0.5, 1.2, 2.0}) {
            double minimumDamage = 1.0;
            double maximumDamage = 0.0;
            for (int angleStep = 0; angleStep < 36; ++angleStep) {
                const double azimuthRadians = (2.0 * std::numbers::pi * static_cast<double>(angleStep)) / 36.0;
                const double value =
                    evaluateGiantImpactCookieCrackDamage(probeRadiusMultiple * 250'000.0, azimuthRadians, 250'000.0,
                                                         34'000.0, 2.0e11, 2.0e7, 12345ULL, 1.8, 1.0);
                minimumDamage = std::min(minimumDamage, value);
                maximumDamage = std::max(maximumDamage, value);
            }
            maximumAzimuthalSpread = std::max(maximumAzimuthalSpread, maximumDamage - minimumDamage);
        }

        requireSimulationCondition(
            failures,
            temperatureSmooth && mobilitySmooth && shortExcursionPreservesCrater && damageAt379 == 0.0 &&
                damageAt380 == 0.0 && damageAt381 > 0.0 && damageAt381 < 0.005 && damageAt500 > 0.95 &&
                damageAtPenetration099 == 0.0 && damageAtPenetration101 > 0.0 && damageAtPenetration101 < 0.005 &&
                rimDamageByerleeLithosphere < 0.5 * rimDamageSurfaceCohesion && maximumAzimuthalSpread == 0.0,
            "K2: Solidus (1320 K), mobility (0.50), Melosh/O'Neill diameter (380 km), and penetration (1.0) "
            "transitions are C^1 smooth, Byerlee yield stress limits outer shock damage, with zero radial wedges");
    }

    // 4. K1: Post-20 km monotonic burial counter preserves exact post-arrival burial for younger crater cohorts and
    // zero-fluence burial pulses while clamping only the per-crater difference B_now - B(F_arrival) at 20 km.
    {
        const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
        const std::vector<float> zeroFloatField(cellCount, 0.0F);
        const std::vector<double> zeroDoubleField(cellCount, 0.0);
        const std::vector<float> coldSkin(cellCount, 300.0F);
        const std::vector<double> solidusField(cellCount, 1370.0);
        const std::vector<double> liquidusField(cellCount, 1650.0);
        const std::vector<double> gravityField(cellCount, 9.81);
        const std::vector<double> densityField(cellCount, 2950.0);
        const std::vector<double> thickLithosphere(cellCount, 40'000.0);
        const auto makeStepInputs = [&](const std::vector<float>& skinField, const std::vector<float>& depositField,
                                        bool enableFlux, double durationSeconds) {
            return CrustalImpactEvolutionInputs{
                .planetRadiusMeters = planetRadiusMeters,
                .stepDurationSeconds = durationSeconds,
                .escapeVelocityMetersPerSecond = 11'186.0,
                .bolideSpeciesCatalog = bolideSpeciesCatalog,
                .surfaceSkinTemperatureKelvin = skinField,
                .structuralCrustSolidusTemperatureKelvin = solidusField,
                .structuralCrustLiquidusTemperatureKelvin = liquidusField,
                .surfaceGravityMetersPerSecondSquared = gravityField,
                .targetRockDensityKilogramsPerCubicMeter = densityField,
                .lithosphereThicknessMeters = thickLithosphere,
                .surfaceFluidMobilityFactors = zeroDoubleField,
                .plateVelocityEastMetersPerSecond = zeroFloatField,
                .plateVelocityNorthMetersPerSecond = zeroFloatField,
                .strainRateInvariantPerSecond = zeroFloatField,
                .plasticDamage = zeroFloatField,
                .stepDepositedSurfaceFluidThicknessMeters = depositField,
                .enableBackgroundBolideFlux = enableFlux,
            };
        };

        bool allAncientBurialsPreserved = true;
        for (const double ancientBurialMeters : {19'950.0, 20'000.0, 21'000.0}) {
            ImpactCraterCatalog catalog{};
            catalog.bombardmentSeed = 42ULL;
            catalog.elapsedBombardmentSeconds = 5.0e8 * chronology::secondsPerJulianYear;
            const std::vector<float> ancientDeposit(cellCount, static_cast<float>(ancientBurialMeters));
            const std::vector<float> freshDeposit(cellCount, 100.0F);

            static_cast<void>(evolveCrustalImpacts(
                surfaceGrid, makeStepInputs(coldSkin, ancientDeposit, true, oneMegayearSeconds), catalog));
            const double fluenceAfterAncient = static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[0U]);

            static_cast<void>(evolveCrustalImpacts(
                surfaceGrid, makeStepInputs(coldSkin, zeroFloatField, true, oneMegayearSeconds), catalog));
            const double fluenceAfterCohort = static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[0U]);

            static_cast<void>(evolveCrustalImpacts(
                surfaceGrid, makeStepInputs(coldSkin, freshDeposit, false, oneMegayearSeconds), catalog));

            const double youngArrivalFluence = 0.5 * (fluenceAfterAncient + fluenceAfterCohort);
            const double readYoungBurial = evaluateBurialFillForArrivalFluence(catalog, 0U, youngArrivalFluence);
            const double readAncientBurial = evaluateBurialFillForArrivalFluence(catalog, 0U, 0.0);
            allAncientBurialsPreserved &=
                (std::abs(readYoungBurial - 100.0) < 0.05) &&
                (std::abs(readAncientBurial -
                          std::min(ancientBurialMeters + 100.0, maximumCumulativeBurialDepthMeters)) < 0.5);
        }

        // Two separated zero-fluence burial pulses accumulate without clipping older-cohort burial before 20 km.
        ImpactCraterCatalog pulseCatalog{};
        pulseCatalog.bombardmentSeed = 42ULL;
        pulseCatalog.elapsedBombardmentSeconds = 5.0e8 * chronology::secondsPerJulianYear;
        static_cast<void>(evolveCrustalImpacts(
            surfaceGrid, makeStepInputs(coldSkin, zeroFloatField, true, oneMegayearSeconds), pulseCatalog));
        const double cohortFluence = 0.5 * static_cast<double>(pulseCatalog.cellImpactFluencePerSquareKilometer[0U]);
        const std::vector<float> pulseDeposit(cellCount, 120.0F);
        static_cast<void>(evolveCrustalImpacts(
            surfaceGrid, makeStepInputs(coldSkin, pulseDeposit, false, oneMegayearSeconds), pulseCatalog));
        static_cast<void>(evolveCrustalImpacts(
            surfaceGrid, makeStepInputs(coldSkin, pulseDeposit, false, oneMegayearSeconds), pulseCatalog));
        const double doublePulseBurial = evaluateBurialFillForArrivalFluence(pulseCatalog, 0U, cohortFluence);
        requireSimulationCondition(
            failures, allAncientBurialsPreserved && std::abs(doublePulseBurial - 240.0) < 0.05,
            "K1: Unclamped monotonic burial counter preserves exact +100 m post-arrival burial past 19.95/20/21 km "
            "ancient cover and accumulates separated zero-fluence pulses");

        // 5. K2 (solidus continuity): Thermal viscous crater relaxation has zero jump across T_solidus = 1370 K and
        // matches 2 x 0.5 Myr step splitting.
        const auto runThermalRelaxation = [&](double skinKelvin, int substeps) {
            ImpactCraterCatalog catalog{};
            catalog.bombardmentSeed = 42ULL;
            catalog.elapsedBombardmentSeconds = 5.0e8 * chronology::secondsPerJulianYear;
            catalog.cellBakedImpactReliefMeters.assign(cellCount, 100.0F);
            const std::vector<float> skinField(cellCount, static_cast<float>(skinKelvin));
            const double substepDuration = oneMegayearSeconds / static_cast<double>(substeps);
            for (int step = 0; step < substeps; ++step) {
                static_cast<void>(evolveCrustalImpacts(
                    surfaceGrid, makeStepInputs(skinField, zeroFloatField, false, substepDuration), catalog));
            }
            return static_cast<double>(catalog.cellBakedImpactReliefMeters[0U]);
        };

        const double reliefAtSolidus = runThermalRelaxation(1370.0, 1);
        const double reliefJustAboveSolidus = runThermalRelaxation(1370.001, 1);
        const double reliefSplitTwoSubsteps = runThermalRelaxation(1370.0, 2);
        const double reliefColdRock = runThermalRelaxation(300.0, 1);
        requireSimulationCondition(
            failures,
            std::abs(reliefJustAboveSolidus - reliefAtSolidus) < 1.0e-2 &&
                std::abs(reliefSplitTwoSubsteps - reliefAtSolidus) < 1.0e-3 &&
                std::abs(reliefColdRock - 100.0) < 1.0e-4,
            "K2: Thermal viscous crater relaxation is continuous across T_solidus = 1370 K (zero cliff), "
            "invariant under 1 vs 2 step splitting, and preserves cold 300 K relief");
    }
}

} // namespace derivean::simulation::test
