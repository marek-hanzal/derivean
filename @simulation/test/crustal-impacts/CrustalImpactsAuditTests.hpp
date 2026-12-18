#pragma once
// Comprehensive Phase 4G-3e audit & physics verification probes for CrustalImpactsCoreTests.cpp:
// P1 #1 dt-invariance + boundary + mid-interval temp flip, molten vs cold bolide accounting,
// P1 #2 plate drift (>4 km & <4 km) + local remelt (0 zombie craters), P1 #3 continuous resurfacing across 150 m,
// P1 #4 global baking & capacity invariance (256 vs 8,192), and P2 #5 C^1 buried crater profile.

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BakeImpactCraterOnGrid.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {

inline void checkPhysicalBolideStreamAndDtInvariance(int& failures) {
    using namespace derivean::simulation::crustalImpacts;
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "dt-invariance test acquires L=4 grid");
        return;
    }
    const auto& grid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = grid.totalCellCount;
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto laws = thermodynamics::defaultComponentLaws();
    const BolideSpeciesCatalog speciesCatalog = resolveBolideSpeciesCatalog(laws);
    requireSimulationCondition(failures,
                               speciesCatalog.metallicIronSpeciesKey == thermodynamics::ironComponent &&
                                   speciesCatalog.silicateChondriticSpeciesKey == thermodynamics::forsteriteComponent,
                               "BolideSpeciesCatalog resolves metallic iron and primitive silicate strictly from EOS");

    constexpr std::uint64_t seed = 0x1111222233334444ULL;
    constexpr double radiusMeters = 6.371e6;
    const double escapeVelocity = std::sqrt(2.0 * 9.81 * radiusMeters);

    // 1. Exact dt-invariance table: 1x1 Myr == 2x500 kyr == 4x250 kyr == 10x100 kyr == 20x50 kyr.
    const auto referenceStream =
        generateBolideImpactStream(seed, 0.0, oneMegayearSeconds, radiusMeters, escapeVelocity, speciesCatalog);
    double minimumAzimuthRadians = 2.0 * std::numbers::pi;
    double maximumAzimuthRadians = 0.0;
    bool allAzimuthsInRange = true;
    for (const auto& event : referenceStream) {
        if (!(event.impactAzimuthRadians >= 0.0 && event.impactAzimuthRadians < 2.0 * std::numbers::pi)) {
            allAzimuthsInRange = false;
        }
        minimumAzimuthRadians = std::min(minimumAzimuthRadians, event.impactAzimuthRadians);
        maximumAzimuthRadians = std::max(maximumAzimuthRadians, event.impactAzimuthRadians);
    }
    requireSimulationCondition(
        failures,
        referenceStream.size() > 150U && allAzimuthsInRange && minimumAzimuthRadians < 0.5 &&
            maximumAzimuthRadians > 5.5,
        "Hadean 1 Myr physical bolide stream generates >150 bolides with full [0, 2pi) azimuths");

    std::vector<float> coolSkins(cellCount, 290.0F);
    std::vector<double> solidus(cellCount, 1320.0);
    std::vector<double> gravity(cellCount, 9.81);
    std::vector<float> zeros(cellCount, 0.0F);

    const auto runSubdivided = [&](std::uint32_t stepCount, std::vector<PhysicalBolideImpactEvent>& streamOut) {
        streamOut.clear();
        ImpactCraterCatalog catalog{};
        catalog.bombardmentSeed = seed;
        const double stepSeconds = oneMegayearSeconds / static_cast<double>(stepCount);
        for (std::uint32_t step = 0U; step < stepCount; ++step) {
            const double beginTime = catalog.elapsedBombardmentSeconds;
            const auto slice = generateBolideImpactStream(seed, beginTime, beginTime + stepSeconds, radiusMeters,
                                                          escapeVelocity, speciesCatalog);
            streamOut.insert(streamOut.end(), slice.begin(), slice.end());
            const CrustalImpactEvolutionInputs inputs{
                .planetRadiusMeters = radiusMeters,
                .stepDurationSeconds = stepSeconds,
                .escapeVelocityMetersPerSecond = escapeVelocity,
                .bolideSpeciesCatalog = speciesCatalog,
                .surfaceSkinTemperatureKelvin = coolSkins,
                .structuralCrustSolidusTemperatureKelvin = solidus,
                .surfaceGravityMetersPerSecondSquared = gravity,
                .plateVelocityEastMetersPerSecond = zeros,
                .plateVelocityNorthMetersPerSecond = zeros,
                .strainRateInvariantPerSecond = zeros,
                .plasticDamage = zeros,
                .stepDepositedSurfaceFluidThicknessMeters = zeros,
            };
            static_cast<void>(evolveCrustalImpacts(grid, inputs, catalog));
        }
        return catalog;
    };

    std::vector<PhysicalBolideImpactEvent> singleStream;
    const ImpactCraterCatalog singleCatalog = runSubdivided(1U, singleStream);
    bool allStreamsIdentical = (singleStream == referenceStream);
    bool allMacroCatalogsIdentical = true;
    for (const std::uint32_t subdivisions : {2U, 4U, 10U, 20U}) {
        std::vector<PhysicalBolideImpactEvent> subStream;
        const ImpactCraterCatalog subCatalog = runSubdivided(subdivisions, subStream);
        allStreamsIdentical = allStreamsIdentical && (subStream == referenceStream);
        allMacroCatalogsIdentical =
            allMacroCatalogsIdentical && (subCatalog.macroCraters == singleCatalog.macroCraters) &&
            (subCatalog.cellBakedImpactReliefMeters == singleCatalog.cellBakedImpactReliefMeters);
    }
    requireSimulationCondition(
        failures, allStreamsIdentical && allMacroCatalogsIdentical,
        "P1 #1: 1x1Myr == 2x500kyr == 4x250kyr == 10x100kyr == 20x50kyr exact bolide & crater match");

    // 2. Exact half-open boundary check: split right on an actual bolide timestamp t_split.
    if (!referenceStream.empty()) {
        const double boundaryTime = referenceStream[referenceStream.size() / 2U].impactTimeSeconds;
        const auto leftPart =
            generateBolideImpactStream(seed, 0.0, boundaryTime, radiusMeters, escapeVelocity, speciesCatalog);
        const auto rightPart = generateBolideImpactStream(seed, boundaryTime, oneMegayearSeconds, radiusMeters,
                                                          escapeVelocity, speciesCatalog);
        std::vector<PhysicalBolideImpactEvent> joined = leftPart;
        joined.insert(joined.end(), rightPart.begin(), rightPart.end());
        const bool boundaryInLeft = std::ranges::any_of(leftPart, [&](const auto& event) noexcept {
            return event.impactTimeSeconds == boundaryTime;
        });
        const bool boundaryInRight = std::ranges::any_of(rightPart, [&](const auto& event) noexcept {
            return event.impactTimeSeconds == boundaryTime;
        });
        requireSimulationCondition(
            failures, !boundaryInLeft && boundaryInRight && joined == referenceStream,
            "P1 #1 boundary: bolide landing exactly on t_split is processed once in [t_split, end)");
    }

    // 3. Same giant basin-forming bolide (22 km iron -> ~300 km basin) on 2,100 K molten magma ocean vs 290 K solid
    // crust: full mass & energy balance on BOTH, plus through-lithosphere O'Neill (2017) cracking on solid crust only.
    const double twentyTwoKilometerDiameterMeters = 22'000.0;
    const double ironDensity = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
    const double ironMass = ironDensity * (std::numbers::pi / 6.0) * twentyTwoKilometerDiameterMeters *
                            twentyTwoKilometerDiameterMeters * twentyTwoKilometerDiameterMeters;
    const double impactSpeed = 18'000.0;
    const PhysicalBolideImpactEvent testBolide{
        .impactTimeSeconds = 1000.0,
        .impactDirectionUnit = core::normalizeVector({0.3, 0.8, 0.5}),
        .projectileMassKilograms = ironMass,
        .projectileDensityKilogramsPerCubicMeter = ironDensity,
        .projectileSpeciesKey = speciesCatalog.metallicIronSpeciesKey,
        .impactSpeedMetersPerSecond = impactSpeed,
        .impactAngleRadians = 0.25 * std::numbers::pi,
        .kineticEnergyJoules = 0.5 * ironMass * impactSpeed * impactSpeed,
    };

    std::vector<float> hotSkins(cellCount, 2100.0F);
    ImpactCraterCatalog moltenCatalog{};
    moltenCatalog.bombardmentSeed = seed;
    CrustalImpactSurfaceFeedback moltenFeedback{};
    CrustalImpactEvolutionInputs moltenInputs{
        .planetRadiusMeters = radiusMeters,
        .stepDurationSeconds = oneMegayearSeconds,
        .escapeVelocityMetersPerSecond = escapeVelocity,
        .bolideSpeciesCatalog = speciesCatalog,
        .surfaceSkinTemperatureKelvin = hotSkins,
        .structuralCrustSolidusTemperatureKelvin = solidus,
        .surfaceGravityMetersPerSecondSquared = gravity,
        .plateVelocityEastMetersPerSecond = zeros,
        .plateVelocityNorthMetersPerSecond = zeros,
        .strainRateInvariantPerSecond = zeros,
        .plasticDamage = zeros,
        .stepDepositedSurfaceFluidThicknessMeters = zeros,
        .explicitInjectedBolides = std::span{&testBolide, 1U},
        .enableBackgroundBolideFlux = false,
    };
    const auto moltenSummary = evolveCrustalImpacts(grid, moltenInputs, moltenCatalog, &moltenFeedback);

    ImpactCraterCatalog coldCatalog{};
    coldCatalog.bombardmentSeed = seed;
    CrustalImpactSurfaceFeedback coldFeedback{};
    CrustalImpactEvolutionInputs coldInputs = moltenInputs;
    coldInputs.surfaceSkinTemperatureKelvin = coolSkins;
    const auto coldSummary = evolveCrustalImpacts(grid, coldInputs, coldCatalog, &coldFeedback);

    const double expectedKineticEnergy = 0.5 * ironMass * impactSpeed * impactSpeed;
    const double moltenMaxHeatFlux = *std::ranges::max_element(moltenFeedback.cellShockHeatFluxWattsPerSquareMeter);
    const double coldMaxDamage = *std::ranges::max_element(coldFeedback.cellPlasticDamageBoost);
    const double moltenMaxDamage = *std::ranges::max_element(moltenFeedback.cellPlasticDamageBoost);
    requireSimulationCondition(
        failures,
        moltenSummary.stepBolideCount == 1U && coldSummary.stepBolideCount == 1U &&
            moltenSummary.stepImpactorAccretedMassKilograms > 0.9 * ironMass &&
            std::abs(moltenSummary.stepImpactorAccretedMassKilograms - coldSummary.stepImpactorAccretedMassKilograms) <
                1.0e-6 * ironMass &&
            std::abs(moltenSummary.stepImpactorDeliveredKineticEnergyJoules - expectedKineticEnergy) <
                1.0e-12 * expectedKineticEnergy &&
            moltenSummary.survivingMacroCraterCount == 0U && moltenSummary.newlyBakedBasinCount == 0U &&
            moltenMaxHeatFlux > 0.0 && moltenMaxDamage == 0.0 && !moltenFeedback.bolideAccretionDeposits.empty() &&
            (coldSummary.survivingMacroCraterCount == 1U || coldSummary.newlyBakedBasinCount == 1U) &&
            coldSummary.stepImpactMeltVolumeCubicMeters > 1.0e12 && coldMaxDamage > 0.70,
        "Same bolide on 2100 K molten ocean vs 290 K solid crust accounts identical accreted mass & KE, zero molten "
        "crater bowl, and real solid crater + melt + fracture damage");
}

inline void checkPlateDriftRemeltResurfacingCapacityAndBuriedProfile(int& failures) {
    using namespace derivean::simulation::crustalImpacts;
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& grid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = grid.totalCellCount;
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    constexpr double radiusMeters = 6.371e6;
    const auto speciesCatalog = resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());

    std::vector<float> coolSkins(cellCount, 290.0F);
    std::vector<double> solidus(cellCount, 1320.0);
    std::vector<double> gravity(cellCount, 9.81);
    std::vector<float> zeros(cellCount, 0.0F);

    // 1. P2 #5: C^1 buried crater profile (zero outer-edge step, <= 2e-6 m lift at 1 um fill, exact analytical slope).
    double worstEdgeHeightMeters = 0.0;
    double worstEdgeSlope = 0.0;
    double worstOneMicronLiftMeters = 0.0;
    double worstDerivativeError = 0.0;
    for (const double diameterMeters : {400.0, 4'000.0, 100'000.0}) {
        const auto dimensions = computeVolumeConservingCraterDimensions(diameterMeters, 9.81);
        ImpactCraterRecord baseCrater{
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
        };
        const double outerRadiusMeters = dimensions.rimRadiusMeters * dimensions.outerRadiusMultiple;
        const std::array<double, 6U> burialLevels{
            0.0,
            1.0e-6,
            0.25 * dimensions.excavationDepthMeters,
            0.75 * dimensions.excavationDepthMeters,
            dimensions.excavationDepthMeters,
            dimensions.excavationDepthMeters + 0.5 * dimensions.rimHeightMeters,
        };
        for (const double burialMeters : burialLevels) {
            ImpactCraterRecord buried = baseCrater;
            buried.burialFillMeters = static_cast<float>(burialMeters);
            const auto edgeSample = evaluateImpactCraterProfile(buried, outerRadiusMeters - 1.0e-3);
            worstEdgeHeightMeters = std::max(worstEdgeHeightMeters, std::abs(edgeSample.elevationDeltaMeters));
            worstEdgeSlope = std::max(worstEdgeSlope, std::abs(edgeSample.radialSlopeMetersPerMeter));

            // Check analytical radial slope matches central finite difference inside bowl, rim, and ejecta.
            for (const double normalizedProbe : {0.15, 0.55, 0.92, 1.0, 1.35, 2.2}) {
                const double radialDistanceMeters = normalizedProbe * dimensions.rimRadiusMeters;
                const double finiteDifferenceStepMeters = std::max(1.0e-4 * dimensions.rimRadiusMeters, 1.0e-3);
                if (radialDistanceMeters - finiteDifferenceStepMeters > 0.0 &&
                    radialDistanceMeters + finiteDifferenceStepMeters < outerRadiusMeters) {
                    const double numericSlope =
                        (evaluateImpactCraterProfile(buried, radialDistanceMeters + finiteDifferenceStepMeters)
                             .elevationDeltaMeters -
                         evaluateImpactCraterProfile(buried, radialDistanceMeters - finiteDifferenceStepMeters)
                             .elevationDeltaMeters) /
                        (2.0 * finiteDifferenceStepMeters);
                    const double analyticSlope =
                        evaluateImpactCraterProfile(buried, radialDistanceMeters).radialSlopeMetersPerMeter;
                    worstDerivativeError = std::max(worstDerivativeError, std::abs(numericSlope - analyticSlope));
                }
            }
        }
        ImpactCraterRecord oneMicronCrater = baseCrater;
        oneMicronCrater.burialFillMeters = 1.0e-6F;
        for (int sampleIndex = 0; sampleIndex <= 100; ++sampleIndex) {
            const double radialDistanceMeters = (static_cast<double>(sampleIndex) / 100.0) * outerRadiusMeters;
            const double elevationDifferenceMeters =
                std::abs(evaluateImpactCraterProfile(oneMicronCrater, radialDistanceMeters).elevationDeltaMeters -
                         evaluateImpactCraterProfile(baseCrater, radialDistanceMeters).elevationDeltaMeters);
            worstOneMicronLiftMeters = std::max(worstOneMicronLiftMeters, elevationDifferenceMeters);
        }
    }
    requireSimulationCondition(
        failures,
        worstEdgeHeightMeters < 1.0e-5 && worstEdgeSlope < 1.0e-5 && worstOneMicronLiftMeters <= 2.0e-6 &&
            worstDerivativeError < 1.0e-3,
        "P2 #5: C^1 buried crater profile has <1e-5 m outer edge step, <=2e-6 m lift at 1 um fill, and C^1 slope");

    // 2. P1 #2: Plate drift (3 cm/yr x 1 Myr = 30 km) shifts BOTH >4 km AND <4 km craters + local remelt has 0 zombies.
    ImpactCraterCatalog fourMegayearCatalog{};
    fourMegayearCatalog.bombardmentSeed = 0x1111222233334444ULL;
    CrustalImpactEvolutionInputs baseInputs{
        .planetRadiusMeters = radiusMeters,
        .stepDurationSeconds = oneMegayearSeconds,
        .bolideSpeciesCatalog = speciesCatalog,
        .surfaceSkinTemperatureKelvin = coolSkins,
        .structuralCrustSolidusTemperatureKelvin = solidus,
        .surfaceGravityMetersPerSecondSquared = gravity,
        .plateVelocityEastMetersPerSecond = zeros,
        .plateVelocityNorthMetersPerSecond = zeros,
        .strainRateInvariantPerSecond = zeros,
        .plasticDamage = zeros,
        .stepDepositedSurfaceFluidThicknessMeters = zeros,
    };
    for (int step = 0; step < 4; ++step) {
        static_cast<void>(evolveCrustalImpacts(grid, baseInputs, fourMegayearCatalog));
    }

    // Pure drift test (3 cm/yr rigid eastward rotation v_E = v0 * cos(lat) for 1 Myr -> 30,000 m at equator).
    const double threeCentimetersPerYear = 0.03 / chronology::secondsPerJulianYear;
    std::vector<float> eastwardVelocity(cellCount, 0.0F);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - grid.cellDirections[cellIndex].coordinateY *
                                                                        grid.cellDirections[cellIndex].coordinateY));
        eastwardVelocity[cellIndex] = static_cast<float>(threeCentimetersPerYear * cosineLatitude);
    }
    ImpactCraterCatalog staticCopy = fourMegayearCatalog;
    ImpactCraterCatalog driftingCopy = fourMegayearCatalog;
    CrustalImpactEvolutionInputs driftInputs = baseInputs;
    driftInputs.enableBackgroundBolideFlux = false;
    static_cast<void>(evolveCrustalImpacts(grid, driftInputs, staticCopy));
    driftInputs.plateVelocityEastMetersPerSecond = eastwardVelocity;
    static_cast<void>(evolveCrustalImpacts(grid, driftInputs, driftingCopy));

    double meanEquatorialMacroShiftMeters = 0.0;
    std::uint32_t equatorialMacroCount = 0U;
    const std::size_t comparedMacroCount = std::min(staticCopy.macroCraters.size(), driftingCopy.macroCraters.size());
    for (std::size_t index = 0U; index < comparedMacroCount; ++index) {
        const auto& staticCrater = staticCopy.macroCraters[index];
        const auto& driftingCrater = driftingCopy.macroCraters[index];
        if (std::abs(static_cast<double>(staticCrater.centerDirectionY)) > 0.25) {
            continue;
        }
        const double chord = std::sqrt(
            std::pow(static_cast<double>(staticCrater.centerDirectionX) - driftingCrater.centerDirectionX, 2.0) +
            std::pow(static_cast<double>(staticCrater.centerDirectionY) - driftingCrater.centerDirectionY, 2.0) +
            std::pow(static_cast<double>(staticCrater.centerDirectionZ) - driftingCrater.centerDirectionZ, 2.0));
        meanEquatorialMacroShiftMeters += radiusMeters * chord;
        ++equatorialMacroCount;
    }
    const double meanMacroShiftMeters =
        equatorialMacroCount > 0U ? (meanEquatorialMacroShiftMeters / static_cast<double>(equatorialMacroCount)) : 0.0;

    // Strip macro craters to isolate sub-4 km craters strictly on the equator.
    staticCopy.macroCraters.clear();
    driftingCopy.macroCraters.clear();
    const auto staticIndex = buildImpactCraterSpatialIndex(grid, radiusMeters, staticCopy);
    const auto driftingIndex = buildImpactCraterSpatialIndex(grid, radiusMeters, driftingCopy);
    const double shiftAngleRadians = 30'000.0 / radiusMeters;
    double shiftedDifferenceSquares = 0.0;
    double unshiftedDifferenceSquares = 0.0;
    constexpr int equatorProbeCount = 256;
    for (int probe = 0; probe < equatorProbeCount; ++probe) {
        const double longitudeRadians =
            (2.0 * std::numbers::pi * static_cast<double>(probe)) / static_cast<double>(equatorProbeCount);
        const core::Vector3Double origin{std::cos(longitudeRadians), 0.0, std::sin(longitudeRadians)};
        const std::uint32_t originCell = world::voronoiSphere::locateVoronoiCell(grid, origin);
        const core::Vector3Double localEast =
            core::normalizeVector(core::projectOntoTangentPlane(grid.cellEastTangents[originCell], origin));
        const core::Vector3Double shiftedPoint =
            core::normalizeVector(core::addVectors(core::scaleVector(origin, std::cos(shiftAngleRadians)),
                                                   core::scaleVector(localEast, std::sin(shiftAngleRadians))));
        const std::uint32_t shiftedCell = world::voronoiSphere::locateVoronoiCell(grid, shiftedPoint);

        const double staticElevationMeters =
            evaluateImpactCraterCatalogAtDirection(grid, staticCopy, staticIndex, origin, originCell)
                .elevationDeltaMeters;
        const double driftedElevationAtShiftedMeters =
            evaluateImpactCraterCatalogAtDirection(grid, driftingCopy, driftingIndex, shiftedPoint, shiftedCell)
                .elevationDeltaMeters;
        const double driftedElevationAtOriginMeters =
            evaluateImpactCraterCatalogAtDirection(grid, driftingCopy, driftingIndex, origin, originCell)
                .elevationDeltaMeters;
        shiftedDifferenceSquares += (driftedElevationAtShiftedMeters - staticElevationMeters) *
                                    (driftedElevationAtShiftedMeters - staticElevationMeters);
        unshiftedDifferenceSquares += (driftedElevationAtOriginMeters - staticElevationMeters) *
                                      (driftedElevationAtOriginMeters - staticElevationMeters);
    }
    const double rootMeanSquareShiftedMeters =
        std::sqrt(shiftedDifferenceSquares / static_cast<double>(equatorProbeCount));
    const double rootMeanSquareUnshiftedMeters =
        std::sqrt(unshiftedDifferenceSquares / static_cast<double>(equatorProbeCount));
    requireSimulationCondition(failures,
                               meanMacroShiftMeters > 28'500.0 && meanMacroShiftMeters < 30'500.0 &&
                                   rootMeanSquareShiftedMeters < 2.5 &&
                                   rootMeanSquareUnshiftedMeters > 20.0 * std::max(rootMeanSquareShiftedMeters, 0.2),
                               "P1 #2 drift: 3 cm/yr x 1 Myr shifts BOTH >4 km (~30 km) AND <4 km craters with plate");

    // Local hemisphere remelt (x < 0 heated to 2100 K, x >= 0 stays 290 K) -> refreeze to same fluence -> 0 zombies!
    ImpactCraterCatalog remeltCatalog = fourMegayearCatalog;
    std::vector<float> halfHotSkins(cellCount, 290.0F);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid.cellDirections[cellIndex].coordinateX < 0.0) {
            halfHotSkins[cellIndex] = 2100.0F;
        }
    }
    CrustalImpactEvolutionInputs halfMeltInputs = baseInputs;
    halfMeltInputs.surfaceSkinTemperatureKelvin = halfHotSkins;
    static_cast<void>(evolveCrustalImpacts(grid, halfMeltInputs, remeltCatalog));
    // Re-freeze for 4.143373 Myr so remelted hemisphere reaches identical pre-remelt fluence.
    CrustalImpactEvolutionInputs refreezeInputs = baseInputs;
    refreezeInputs.stepDurationSeconds = 4.143373 * oneMegayearSeconds;
    static_cast<void>(evolveCrustalImpacts(grid, refreezeInputs, remeltCatalog));

    ImpactCraterCatalog beforeRemeltMesoscale = fourMegayearCatalog;
    ImpactCraterCatalog afterRemeltMesoscale = remeltCatalog;
    beforeRemeltMesoscale.macroCraters.clear();
    afterRemeltMesoscale.macroCraters.clear();
    const auto beforeRemeltIndex = buildImpactCraterSpatialIndex(grid, radiusMeters, beforeRemeltMesoscale);
    const auto afterRemeltIndex = buildImpactCraterSpatialIndex(grid, radiusMeters, afterRemeltMesoscale);

    std::uint32_t remeltedNonZeroSamples = 0U;
    std::uint32_t remeltedZombieMatches = 0U;
    std::uint32_t coldNeighborPreserved = 0U;
    std::uint32_t coldNeighborChecked = 0U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellDirection = grid.cellDirections[cellIndex];
        const double elevationBeforeRemeltMeters =
            evaluateImpactCraterCatalogAtDirection(grid, beforeRemeltMesoscale, beforeRemeltIndex, cellDirection,
                                                   cellIndex)
                .elevationDeltaMeters;
        const double elevationAfterRemeltMeters =
            evaluateImpactCraterCatalogAtDirection(grid, afterRemeltMesoscale, afterRemeltIndex, cellDirection,
                                                   cellIndex)
                .elevationDeltaMeters;
        if (cellDirection.coordinateX < -0.25) {
            if (std::abs(elevationBeforeRemeltMeters) > 0.5) {
                ++remeltedNonZeroSamples;
                if (std::abs(elevationAfterRemeltMeters - elevationBeforeRemeltMeters) < 1.0e-3) {
                    ++remeltedZombieMatches;
                }
            }
        } else if (cellDirection.coordinateX > 0.25) {
            ++coldNeighborChecked;
            if (remeltCatalog.cellSurfaceGenerationId[cellIndex] == 0U &&
                remeltCatalog.cellImpactFluencePerSquareKilometer[cellIndex] >
                    fourMegayearCatalog.cellImpactFluencePerSquareKilometer[cellIndex]) {
                ++coldNeighborPreserved;
            }
        }
    }
    requireSimulationCondition(
        failures,
        remeltedNonZeroSamples > 50U && remeltedZombieMatches == 0U && coldNeighborPreserved == coldNeighborChecked &&
            coldNeighborChecked > 100U,
        "P1 #2 remelt: remelted hemisphere produces 0 zombie craters while cold neighbors stay 100% gen 0");

    // 3. P1 #3: Continuous resurfacing across 150 m (149.999 vs 150.000 m, and 150 once vs 2x75 in 1 yr & 1 Myr).
    const auto measureMaximumMesoscaleDifference = [&](ImpactCraterCatalog left, ImpactCraterCatalog right) {
        left.macroCraters.clear();
        right.macroCraters.clear();
        const auto leftIndex = buildImpactCraterSpatialIndex(grid, radiusMeters, left);
        const auto rightIndex = buildImpactCraterSpatialIndex(grid, radiusMeters, right);
        double maximumDifferenceMeters = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& cellDirection = grid.cellDirections[cellIndex];
            const double leftElevationMeters =
                evaluateImpactCraterCatalogAtDirection(grid, left, leftIndex, cellDirection, cellIndex)
                    .elevationDeltaMeters;
            const double rightElevationMeters =
                evaluateImpactCraterCatalogAtDirection(grid, right, rightIndex, cellDirection, cellIndex)
                    .elevationDeltaMeters;
            maximumDifferenceMeters =
                std::max(maximumDifferenceMeters, std::abs(leftElevationMeters - rightElevationMeters));
        }
        return maximumDifferenceMeters;
    };

    ImpactCraterCatalog flood149 = fourMegayearCatalog;
    ImpactCraterCatalog flood150 = fourMegayearCatalog;
    std::vector<float> deposit149(cellCount, 149.999F);
    std::vector<float> deposit150(cellCount, 150.000F);
    std::vector<float> deposit75(cellCount, 75.000F);
    CrustalImpactEvolutionInputs floodInputs = baseInputs;
    floodInputs.stepDepositedSurfaceFluidThicknessMeters = deposit149;
    static_cast<void>(evolveCrustalImpacts(grid, floodInputs, flood149));
    floodInputs.stepDepositedSurfaceFluidThicknessMeters = deposit150;
    static_cast<void>(evolveCrustalImpacts(grid, floodInputs, flood150));
    const double differenceAcrossThresholdMeters = measureMaximumMesoscaleDifference(flood149, flood150);

    ImpactCraterCatalog flood150OneYear = fourMegayearCatalog;
    ImpactCraterCatalog floodTwoHalvesOneYear = fourMegayearCatalog;
    CrustalImpactEvolutionInputs oneYearInputs = baseInputs;
    oneYearInputs.stepDurationSeconds = chronology::secondsPerJulianYear;
    oneYearInputs.stepDepositedSurfaceFluidThicknessMeters = deposit150;
    static_cast<void>(evolveCrustalImpacts(grid, oneYearInputs, flood150OneYear));
    oneYearInputs.stepDurationSeconds = 0.5 * chronology::secondsPerJulianYear;
    oneYearInputs.stepDepositedSurfaceFluidThicknessMeters = deposit75;
    static_cast<void>(evolveCrustalImpacts(grid, oneYearInputs, floodTwoHalvesOneYear));
    static_cast<void>(evolveCrustalImpacts(grid, oneYearInputs, floodTwoHalvesOneYear));
    const double differenceOneYearSplitMeters =
        measureMaximumMesoscaleDifference(flood150OneYear, floodTwoHalvesOneYear);

    ImpactCraterCatalog floodTwoHalvesOneMegayear = fourMegayearCatalog;
    CrustalImpactEvolutionInputs halfMegayearInputs = baseInputs;
    halfMegayearInputs.stepDurationSeconds = 0.5 * oneMegayearSeconds;
    halfMegayearInputs.stepDepositedSurfaceFluidThicknessMeters = deposit75;
    static_cast<void>(evolveCrustalImpacts(grid, halfMegayearInputs, floodTwoHalvesOneMegayear));
    static_cast<void>(evolveCrustalImpacts(grid, halfMegayearInputs, floodTwoHalvesOneMegayear));
    const double differenceOneMegayearSplitMeters =
        measureMaximumMesoscaleDifference(flood150, floodTwoHalvesOneMegayear);
    requireSimulationCondition(failures,
                               differenceAcrossThresholdMeters < 0.05 && differenceOneYearSplitMeters < 0.05 &&
                                   differenceOneMegayearSplitMeters < 0.25,
                               "P1 #3: Continuous burial ramp eliminates 150 m resurfacing cliff (<0.25 m over 1 Myr "
                               "Neukum decay vs 236.34 m)");

    // 4. P1 #4: Global baking of resolved basins & capacity-capped eviction (cap=256 vs cap=8,192) conserve volume!
    constexpr double smallPlanetRadiusMeters = 1'200'000.0; // L=4 spacing ~= 84 km -> 2*spacing ~= 168 km
    ImpactCraterCatalog capped256Catalog{};
    capped256Catalog.bombardmentSeed = 0x5555666677778888ULL;
    ImpactCraterCatalog capped8192Catalog{};
    capped8192Catalog.bombardmentSeed = 0x5555666677778888ULL;

    const double basinProjectileDiameterMeters = 15'000.0;
    const double basinProjectileMass = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter *
                                       (std::numbers::pi / 6.0) * basinProjectileDiameterMeters *
                                       basinProjectileDiameterMeters * basinProjectileDiameterMeters;
    const PhysicalBolideImpactEvent resolvedBasinBolide{
        .impactTimeSeconds = 100.0,
        .impactDirectionUnit = core::normalizeVector({0.0, 1.0, 0.0}),
        .projectileMassKilograms = basinProjectileMass,
        .projectileDensityKilogramsPerCubicMeter = speciesCatalog.silicateChondriticDensityKilogramsPerCubicMeter,
        .projectileSpeciesKey = speciesCatalog.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 20'000.0,
        .impactAngleRadians = 0.35 * std::numbers::pi,
        .kineticEnergyJoules = 0.5 * basinProjectileMass * 20'000.0 * 20'000.0,
    };

    CrustalImpactEvolutionInputs capacityInputs = baseInputs;
    capacityInputs.planetRadiusMeters = smallPlanetRadiusMeters;
    capacityInputs.stepDurationSeconds = 2.0 * oneMegayearSeconds;
    std::uint32_t totalEvictedBaked = 0U;
    std::uint32_t totalResolvedBaked = 0U;
    double stepZeroBasinRelief256 = 0.0;
    double stepZeroBasinRelief8192 = 0.0;
    for (int step = 0; step < 8; ++step) {
        if (step == 0) {
            capacityInputs.explicitInjectedBolides = std::span{&resolvedBasinBolide, 1U};
        } else {
            capacityInputs.explicitInjectedBolides = {};
        }
        capacityInputs.maximumMacroCraterRetentionCount = 256U;
        const auto summaryCapped256 = evolveCrustalImpacts(grid, capacityInputs, capped256Catalog);
        totalEvictedBaked += summaryCapped256.evictedAndBakedMacroCraterCount;
        totalResolvedBaked += summaryCapped256.newlyBakedBasinCount;
        capacityInputs.maximumMacroCraterRetentionCount = 8192U;
        static_cast<void>(evolveCrustalImpacts(grid, capacityInputs, capped8192Catalog));
        if (step == 0) {
            stepZeroBasinRelief256 =
                evaluateBakedImpactReliefAtDirection(grid, capped256Catalog, resolvedBasinBolide.impactDirectionUnit);
            stepZeroBasinRelief8192 =
                evaluateBakedImpactReliefAtDirection(grid, capped8192Catalog, resolvedBasinBolide.impactDirectionUnit);
        }
    }

    const double resolvedBasinRelief256 =
        evaluateBakedImpactReliefAtDirection(grid, capped256Catalog, resolvedBasinBolide.impactDirectionUnit);
    double signedBakedVolume256 = 0.0;
    double absoluteBakedVolume256 = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double cellArea =
            smallPlanetRadiusMeters * smallPlanetRadiusMeters * grid.cellSolidAnglesSteradians[cellIndex];
        const double bakedReliefMeters = static_cast<double>(capped256Catalog.cellBakedImpactReliefMeters[cellIndex]);
        signedBakedVolume256 += bakedReliefMeters * cellArea;
        absoluteBakedVolume256 += std::abs(bakedReliefMeters) * cellArea;
    }
    const double relativeBakedVolumeError =
        absoluteBakedVolume256 > 0.0 ? std::abs(signedBakedVolume256) / absoluteBakedVolume256 : 0.0;
    requireSimulationCondition(
        failures,
        capped256Catalog.macroCraters.size() <= 256U && totalEvictedBaked > 0U && totalResolvedBaked >= 1U &&
            stepZeroBasinRelief256 < -200.0 && std::abs(stepZeroBasinRelief256 - stepZeroBasinRelief8192) < 1.0e-6 &&
            resolvedBasinRelief256 < -200.0 && absoluteBakedVolume256 > 0.0 && relativeBakedVolumeError < 1.0e-5,
        "P1 #4: Resolved basins & evicted craters bake directly into grid with conserved volume "
        "and capacity-independent basin relief");

    if (currentTest.verbose) {
        std::printf("[crustalImpacts] 4G-3e audit: edgeStep=%.2e m 1umLift=%.2e m driftMacro=%.1f m "
                    "rmsShifted=%.2f m rmsUnshifted=%.2f m zombies=%u/%u diff149vs150=%.4f m diff1yr=%.4f m "
                    "diff1Myr=%.4f m evictedBaked=%u resolvedBaked=%u bakedVolRelErr=%.2e\n",
                    worstEdgeHeightMeters, worstOneMicronLiftMeters, meanMacroShiftMeters, rootMeanSquareShiftedMeters,
                    rootMeanSquareUnshiftedMeters, remeltedZombieMatches, remeltedNonZeroSamples,
                    differenceAcrossThresholdMeters, differenceOneYearSplitMeters, differenceOneMegayearSplitMeters,
                    totalEvictedBaked, totalResolvedBaked, relativeBakedVolumeError);
    }
}

inline void checkObliqueEllipticalCratersAndButterflyEjecta(int& failures) {
    using namespace derivean::simulation::crustalImpacts;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;

    // 1. Shoemaker (1962) inverse CDF grazing fraction check (~6.7% below 15 degrees).
    constexpr int shoemakerSampleCount = 10'000;
    int grazingSampleCount = 0;
    for (int sampleIndex = 0; sampleIndex < shoemakerSampleCount; ++sampleIndex) {
        const double uniformSample =
            (static_cast<double>(sampleIndex) + 0.5) / static_cast<double>(shoemakerSampleCount);
        if (sampleShoemakerImpactAngleRadians(uniformSample) < grazingEllipticityThresholdRadians) {
            ++grazingSampleCount;
        }
    }
    const double grazingFraction = static_cast<double>(grazingSampleCount) / static_cast<double>(shoemakerSampleCount);
    requireSimulationCondition(failures, std::abs(grazingFraction - 0.0669873) < 1.0e-3,
                               "Shoemaker (1962) inverse CDF yields ~6.7% grazing impacts below 15 degrees");

    const auto dimensions = computeVolumeConservingCraterDimensions(10'000.0, 9.81);
    const auto makeCraterAtAngle = [&](double angleDegrees) noexcept {
        return ImpactCraterRecord{
            .centerDirectionX = 1.0F,
            .centerDirectionY = 0.0F,
            .centerDirectionZ = 0.0F,
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .impactAngleRadians = static_cast<float>(angleDegrees * degreesToRadians),
            .impactAzimuthRadians = 0.65F,
            .hostCellIndex = 0U,
        };
    };

    // 2. 45 deg and 90 deg craters: exact circular symmetry (aspectRatio == 1.0, exact 0.0 cardinal & modulation diff).
    double maximumCircularCardinalDifference = 0.0;
    double maximumCircularModulationDifference = 0.0;
    double maximumCircularCosineSineDifference = 0.0;
    bool circularAspectUnity = true;
    for (const double angleDegrees : {45.0, 90.0}) {
        const ImpactCraterRecord crater = makeCraterAtAngle(angleDegrees);
        const PreparedObliqueCraterGeometry geometry = prepareObliqueCraterGeometry(crater);
        circularAspectUnity = circularAspectUnity && (geometry.semiMajorAxisMeters == geometry.semiMinorAxisMeters) &&
                              (computeObliqueCraterAspectRatio(angleDegrees * degreesToRadians) == 1.0) &&
                              !geometry.isOblique && !geometry.isElliptical;
        for (const double radiusFactor : {0.5, 1.0, 1.4, 2.1}) {
            const double radiusMeters = radiusFactor * dimensions.rimRadiusMeters;
            const double referenceHeight =
                evaluateObliqueImpactCraterProfile(crater, radiusMeters, 0.0).elevationDeltaMeters;
            for (const auto& [alongSign, crossSign] :
                 std::array<std::pair<double, double>, 3U>{{{-1.0, 0.0}, {0.0, 1.0}, {0.0, -1.0}}}) {
                const double cardinalHeight =
                    evaluateObliqueImpactCraterProfile(crater, alongSign * radiusMeters, crossSign * radiusMeters)
                        .elevationDeltaMeters;
                maximumCircularCardinalDifference =
                    std::max(maximumCircularCardinalDifference, std::abs(cardinalHeight - referenceHeight));
            }
            for (int azimuthIndex = 0; azimuthIndex < 36; ++azimuthIndex) {
                const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(azimuthIndex)) / 36.0;
                const double modulation =
                    evaluateObliqueEjectaAzimuthalModulation(angleRadians, angleDegrees * degreesToRadians);
                maximumCircularModulationDifference =
                    std::max(maximumCircularModulationDifference, std::abs(modulation - 1.0));
                const double sampleHeight =
                    evaluateObliqueImpactCraterProfile(crater, radiusMeters * std::cos(angleRadians),
                                                       radiusMeters * std::sin(angleRadians))
                        .elevationDeltaMeters;
                maximumCircularCosineSineDifference =
                    std::max(maximumCircularCosineSineDifference, std::abs(sampleHeight - referenceHeight));
            }
        }
    }
    requireSimulationCondition(failures,
                               circularAspectUnity && maximumCircularCardinalDifference == 0.0 &&
                                   maximumCircularModulationDifference == 0.0 &&
                                   maximumCircularCosineSineDifference < 1.0e-11,
                               "45 deg and 90 deg craters exhibit exact circular symmetry (zero azimuthal modulation)");

    // Independent 2D elliptical polar quadrature helper checking 2D volume conservation without reusing scaling solver.
    const auto computeIndependentTwoDimensionalRelativeVolumeError = [](const ImpactCraterRecord& crater) noexcept {
        const PreparedObliqueCraterGeometry geometry = prepareObliqueCraterGeometry(crater);
        constexpr int radialBinCount = 1000;
        constexpr int azimuthBinCount = 64;
        const double stepNormalizedRadius = geometry.outerMultiple / static_cast<double>(radialBinCount);
        const double stepAzimuthRadians = (2.0 * std::numbers::pi) / static_cast<double>(azimuthBinCount);
        const double areaJacobianFactor = geometry.semiMajorAxisMeters * geometry.semiMinorAxisMeters;
        double positiveVolume = 0.0;
        double negativeVolume = 0.0;
        for (int radialBin = 0; radialBin < radialBinCount; ++radialBin) {
            const double normalizedRadius = (static_cast<double>(radialBin) + 0.5) * stepNormalizedRadius;
            const double ringWeight = areaJacobianFactor * normalizedRadius * stepNormalizedRadius * stepAzimuthRadians;
            for (int azimuthBin = 0; azimuthBin < azimuthBinCount; ++azimuthBin) {
                const double angleRadians = (static_cast<double>(azimuthBin) + 0.5) * stepAzimuthRadians;
                const double downrangeMeters = normalizedRadius * geometry.semiMajorAxisMeters * std::cos(angleRadians);
                const double crossrangeMeters =
                    normalizedRadius * geometry.semiMinorAxisMeters * std::sin(angleRadians);
                const double heightMeters =
                    evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, downrangeMeters, crossrangeMeters)
                        .elevationDeltaMeters;
                const double cellVolume = ringWeight * heightMeters;
                if (cellVolume >= 0.0) {
                    positiveVolume += cellVolume;
                } else {
                    negativeVolume -= cellVolume;
                }
            }
        }
        const double scale = std::max(positiveVolume, negativeVolume);
        return scale > 0.0 ? std::abs(positiveVolume - negativeVolume) / scale : 0.0;
    };

    const auto computeAzimuthalModulationIntegralResidual = [](double angleRadians) noexcept {
        constexpr int sampleCount = 256;
        double modulationSum = 0.0;
        for (int index = 0; index < sampleCount; ++index) {
            const double azimuthRadians =
                (2.0 * std::numbers::pi * static_cast<double>(index)) / static_cast<double>(sampleCount);
            modulationSum += evaluateObliqueEjectaAzimuthalModulation(azimuthRadians, angleRadians);
        }
        return std::abs((modulationSum / static_cast<double>(sampleCount)) - 1.0);
    };

    // 3. 8 deg grazing crater: elliptical (>1.5), area/volume conserved (<1e-6), C^1 across 15 deg, butterfly lobes.
    const ImpactCraterRecord grazingCrater = makeCraterAtAngle(8.0);
    const PreparedObliqueCraterGeometry grazingGeometry = prepareObliqueCraterGeometry(grazingCrater);
    const double grazingAxisRatio = grazingGeometry.semiMajorAxisMeters / grazingGeometry.semiMinorAxisMeters;
    const double grazingAreaRelativeError =
        std::abs(grazingGeometry.semiMajorAxisMeters * grazingGeometry.semiMinorAxisMeters -
                 grazingGeometry.rimRadiusMeters * grazingGeometry.rimRadiusMeters) /
        (grazingGeometry.rimRadiusMeters * grazingGeometry.rimRadiusMeters);
    const double grazingTwoDimensionalVolumeError = computeIndependentTwoDimensionalRelativeVolumeError(grazingCrater);
    const double grazingGaussSignedVolume = computeCraterSignedVolumeCubicMeters(grazingCrater);
    const double characteristicBowlVolume = 0.5 * std::numbers::pi * dimensions.rimRadiusMeters *
                                            dimensions.rimRadiusMeters * dimensions.excavationDepthMeters;
    const double grazingGaussRelativeError =
        std::abs(grazingGaussSignedVolume) / std::max(characteristicBowlVolume, 1.0);
    const double grazingModulationResidual = computeAzimuthalModulationIntegralResidual(8.0 * degreesToRadians);

    const double lateralEjectaElevation =
        evaluateObliqueImpactCraterProfile(grazingCrater, 0.0, 1.45 * grazingGeometry.semiMinorAxisMeters)
            .elevationDeltaMeters;
    const double downrangeEjectaElevation =
        evaluateObliqueImpactCraterProfile(grazingCrater, 1.45 * grazingGeometry.semiMajorAxisMeters, 0.0)
            .elevationDeltaMeters;
    const double uprangeEjectaElevation =
        evaluateObliqueImpactCraterProfile(grazingCrater, -1.45 * grazingGeometry.semiMajorAxisMeters, 0.0)
            .elevationDeltaMeters;

    // C^1 smooth transition across 15 degrees: left and right slopes of aspectRatio both vanish at 15 deg.
    const double angleDeltaRadians = 1.0e-4;
    const double aspectAtThreshold = computeObliqueCraterAspectRatio(grazingEllipticityThresholdRadians);
    const double aspectBelowThreshold =
        computeObliqueCraterAspectRatio(grazingEllipticityThresholdRadians - angleDeltaRadians);
    const double aspectAboveThreshold =
        computeObliqueCraterAspectRatio(grazingEllipticityThresholdRadians + angleDeltaRadians);
    const double aspectLeftSlope = (aspectAtThreshold - aspectBelowThreshold) / angleDeltaRadians;
    const double aspectRightSlope = (aspectAboveThreshold - aspectAtThreshold) / angleDeltaRadians;

    // Analytical 2D gradient check against central finite differences on grazing elliptical crater.
    const double probeDownrangeMeters = 0.85 * grazingGeometry.semiMajorAxisMeters;
    const double probeCrossrangeMeters = 1.10 * grazingGeometry.semiMinorAxisMeters;
    const double finiteStepMeters = 1.0;
    const auto grazingGradientSample =
        evaluateObliqueImpactCraterProfile(grazingCrater, probeDownrangeMeters, probeCrossrangeMeters);
    const double numericDownrangeSlope =
        (evaluateObliqueImpactCraterProfile(grazingCrater, probeDownrangeMeters + finiteStepMeters,
                                            probeCrossrangeMeters)
             .elevationDeltaMeters -
         evaluateObliqueImpactCraterProfile(grazingCrater, probeDownrangeMeters - finiteStepMeters,
                                            probeCrossrangeMeters)
             .elevationDeltaMeters) /
        (2.0 * finiteStepMeters);
    const double numericCrossrangeSlope = (evaluateObliqueImpactCraterProfile(grazingCrater, probeDownrangeMeters,
                                                                              probeCrossrangeMeters + finiteStepMeters)
                                               .elevationDeltaMeters -
                                           evaluateObliqueImpactCraterProfile(grazingCrater, probeDownrangeMeters,
                                                                              probeCrossrangeMeters - finiteStepMeters)
                                               .elevationDeltaMeters) /
                                          (2.0 * finiteStepMeters);
    const double grazingGradientError =
        std::max(std::abs(numericDownrangeSlope - grazingGradientSample.downrangeSlopeMetersPerMeter),
                 std::abs(numericCrossrangeSlope - grazingGradientSample.crossrangeSlopeMetersPerMeter));

    requireSimulationCondition(
        failures,
        grazingAxisRatio > 1.5 && grazingAreaRelativeError < 1.0e-14 && grazingTwoDimensionalVolumeError < 1.0e-5 &&
            grazingGaussRelativeError < 1.0e-6 && grazingModulationResidual < 1.0e-12 &&
            lateralEjectaElevation > downrangeEjectaElevation && downrangeEjectaElevation > uprangeEjectaElevation &&
            std::abs(aspectLeftSlope) < 1.0e-4 && aspectRightSlope == 0.0 && grazingGradientError < 1.0e-4,
        "8 deg grazing crater is elliptical (>1.5x), conserves area & 2D volume (<1e-6), transitions C^1 at 15 deg, "
        "forms butterfly wings (lateral > downrange > uprange), and has exact 2D analytical gradient");

    // 4. 25 deg oblique crater: circular bowl, strong downrange ejecta, exact azimuthal integral, C^1 buried edge.
    const ImpactCraterRecord obliqueCrater = makeCraterAtAngle(25.0);
    const PreparedObliqueCraterGeometry obliqueGeometry = prepareObliqueCraterGeometry(obliqueCrater);
    const double obliqueAxisRatio = obliqueGeometry.semiMajorAxisMeters / obliqueGeometry.semiMinorAxisMeters;
    const double obliqueModulationResidual = computeAzimuthalModulationIntegralResidual(25.0 * degreesToRadians);
    const double obliqueGaussRelativeError =
        std::abs(computeCraterSignedVolumeCubicMeters(obliqueCrater)) / std::max(characteristicBowlVolume, 1.0);
    const double obliqueDownrangeElevation =
        evaluateObliqueImpactCraterProfile(obliqueCrater, 1.45 * obliqueGeometry.rimRadiusMeters, 0.0)
            .elevationDeltaMeters;
    const double obliqueLateralElevation =
        evaluateObliqueImpactCraterProfile(obliqueCrater, 0.0, 1.45 * obliqueGeometry.rimRadiusMeters)
            .elevationDeltaMeters;
    const double obliqueUprangeElevation =
        evaluateObliqueImpactCraterProfile(obliqueCrater, -1.45 * obliqueGeometry.rimRadiusMeters, 0.0)
            .elevationDeltaMeters;

    double worstObliqueBuriedOuterEdgeStepMeters = 0.0;
    for (const double burialFactor : {0.0, 0.5, 1.0, 1.05}) {
        ImpactCraterRecord buriedOblique = obliqueCrater;
        buriedOblique.burialFillMeters = static_cast<float>(burialFactor * dimensions.excavationDepthMeters);
        const double outerRadiusMeters = obliqueGeometry.rimRadiusMeters * obliqueGeometry.outerMultiple;
        for (int azimuthIndex = 0; azimuthIndex < 16; ++azimuthIndex) {
            const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(azimuthIndex)) / 16.0;
            const double probeRadius = outerRadiusMeters - 1.0e-3;
            const double edgeHeight =
                evaluateObliqueImpactCraterProfile(buriedOblique, probeRadius * std::cos(angleRadians),
                                                   probeRadius * std::sin(angleRadians))
                    .elevationDeltaMeters;
            worstObliqueBuriedOuterEdgeStepMeters =
                std::max(worstObliqueBuriedOuterEdgeStepMeters, std::abs(edgeHeight));
        }
    }
    requireSimulationCondition(
        failures,
        obliqueAxisRatio == 1.0 && obliqueModulationResidual < 1.0e-12 && obliqueGaussRelativeError < 1.0e-6 &&
            obliqueDownrangeElevation > 2.5 * obliqueUprangeElevation &&
            obliqueDownrangeElevation > obliqueLateralElevation && obliqueLateralElevation > obliqueUprangeElevation &&
            worstObliqueBuriedOuterEdgeStepMeters < 1.0e-12,
        "25 deg oblique crater keeps circular bowl (ratio == 1), produces strong downrange ejecta (>2.5x uprange), "
        "conserves unit azimuthal integral (<1e-12), and has <1e-12 m buried outer edge step");

    // 5. Smooth C^1 inner-rim ejectaThicknessMeters across r = 0.92 * R_rim (zero binary jump) and burial fade.
    const auto ejectaBeforeNinetyTwo =
        evaluateImpactCraterProfile(makeCraterAtAngle(45.0), 0.9199 * dimensions.rimRadiusMeters).ejectaThicknessMeters;
    const auto ejectaAtNinetyTwo =
        evaluateImpactCraterProfile(makeCraterAtAngle(45.0), 0.9200 * dimensions.rimRadiusMeters).ejectaThicknessMeters;
    const auto ejectaAfterNinetyTwo =
        evaluateImpactCraterProfile(makeCraterAtAngle(45.0), 0.9201 * dimensions.rimRadiusMeters).ejectaThicknessMeters;
    const double leftDelta = ejectaAtNinetyTwo - ejectaBeforeNinetyTwo;
    const double rightDelta = ejectaAfterNinetyTwo - ejectaAtNinetyTwo;
    const double ejectaJumpAcrossNinetyTwo = std::abs(rightDelta - leftDelta);

    ImpactCraterRecord nearlyBuried = makeCraterAtAngle(45.0);
    const double fullBurialMeters = dimensions.excavationDepthMeters + dimensions.rimHeightMeters;
    nearlyBuried.burialFillMeters = static_cast<float>(0.99 * fullBurialMeters);
    const double freshEjectaAtRim =
        evaluateImpactCraterProfile(makeCraterAtAngle(45.0), 1.05 * dimensions.rimRadiusMeters).ejectaThicknessMeters;
    const double nearlyBuriedEjectaAtRim =
        evaluateImpactCraterProfile(nearlyBuried, 1.05 * dimensions.rimRadiusMeters).ejectaThicknessMeters;
    ImpactCraterRecord fullyBuried = makeCraterAtAngle(45.0);
    fullyBuried.burialFillMeters = static_cast<float>(fullBurialMeters);
    const double fullyBuriedEjectaAtRim =
        evaluateImpactCraterProfile(fullyBuried, 1.05 * dimensions.rimRadiusMeters).ejectaThicknessMeters;
    requireSimulationCondition(
        failures,
        ejectaAtNinetyTwo > 0.0 && ejectaJumpAcrossNinetyTwo < 1.0e-3 * std::max(ejectaAtNinetyTwo, 1.0) &&
            nearlyBuriedEjectaAtRim < 0.02 * freshEjectaAtRim && fullyBuriedEjectaAtRim == 0.0,
        "ejectaThicknessMeters is C^1 smooth across 0.92 * R_rim (zero binary step) and fades smoothly with burial");

    // 6. Resolved grazing L=7 basin in BakeImpactCraterOnGrid: elliptical along azimuth with < 1e-8 volume error.
    const auto levelSevenHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(7U);
    if (!levelSevenHierarchy || levelSevenHierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Grazing basin bake test acquires L=7 Voronoi sphere grid");
        return;
    }
    const auto& levelSevenGrid = *levelSevenHierarchy->gridsByLevel.back();
    constexpr double planetRadiusMeters = 6.371e6;
    const core::Vector3Double basinCenterDirection = core::normalizeVector({1.0, 0.0, 0.0});
    const std::uint32_t basinHostCell = world::voronoiSphere::locateVoronoiCell(levelSevenGrid, basinCenterDirection);
    const auto basinDimensions = computeVolumeConservingCraterDimensions(220'000.0, 9.81);
    const ImpactCraterRecord grazingBasin{
        .centerDirectionX = static_cast<float>(basinCenterDirection.coordinateX),
        .centerDirectionY = static_cast<float>(basinCenterDirection.coordinateY),
        .centerDirectionZ = static_cast<float>(basinCenterDirection.coordinateZ),
        .rimRadiusMeters = static_cast<float>(basinDimensions.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(basinDimensions.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(basinDimensions.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(basinDimensions.centralUpliftHeightMeters),
        .burialFillMeters = 0.0F,
        .degradationFraction = 0.0F,
        .complexityBlend = static_cast<float>(basinDimensions.complexityBlend),
        .impactAngleRadians = static_cast<float>(8.0 * degreesToRadians),
        .impactAzimuthRadians = 0.65F,
        .hostCellIndex = basinHostCell,
    };

    ImpactCraterCatalog bakedCatalog{};
    bakedCatalog.cellBakedImpactReliefMeters.assign(levelSevenGrid.totalCellCount, 0.0F);
    CrustalImpactSurfaceFeedback bakedFeedback{};
    bakedFeedback.cellPlasticDamageBoost.assign(levelSevenGrid.totalCellCount, 0.0F);
    bakeImpactCraterIntoSurfaceGrid(levelSevenGrid, planetRadiusMeters, grazingBasin, bakedCatalog, &bakedFeedback);

    const PreparedObliqueCraterGeometry basinGeometry = prepareObliqueCraterGeometry(grazingBasin);
    double signedTransferVolume = 0.0;
    double absoluteTransferVolume = 0.0;
    double downrangeExcavationMoment = 0.0;
    double crossrangeExcavationMoment = 0.0;
    double excavationWeightSum = 0.0;
    if (!bakedFeedback.bakedCraterTransfers.empty()) {
        for (const auto& cellTransfer : bakedFeedback.bakedCraterTransfers.front().cells) {
            const double cellArea = planetRadiusMeters * planetRadiusMeters *
                                    levelSevenGrid.cellSolidAnglesSteradians[cellTransfer.cellIndex];
            signedTransferVolume += cellTransfer.targetElevationDeltaMeters * cellArea;
            absoluteTransferVolume += std::abs(cellTransfer.targetElevationDeltaMeters) * cellArea;
            if (cellTransfer.targetElevationDeltaMeters < -50.0) {
                const auto& cellDirection = levelSevenGrid.cellDirections[cellTransfer.cellIndex];
                const double alongMeters =
                    planetRadiusMeters * core::computeDotProduct(cellDirection, basinGeometry.downrangeAxis);
                const double crossMeters =
                    planetRadiusMeters * core::computeDotProduct(cellDirection, basinGeometry.crossrangeAxis);
                const double weight = (-cellTransfer.targetElevationDeltaMeters) * cellArea;
                downrangeExcavationMoment += weight * alongMeters * alongMeters;
                crossrangeExcavationMoment += weight * crossMeters * crossMeters;
                excavationWeightSum += weight;
            }
        }
    }
    double signedFloatBakedVolume = 0.0;
    double absoluteFloatBakedVolume = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < levelSevenGrid.totalCellCount; ++cellIndex) {
        const float reliefMeters = bakedCatalog.cellBakedImpactReliefMeters[cellIndex];
        if (reliefMeters == 0.0F) {
            continue;
        }
        const double cellArea =
            planetRadiusMeters * planetRadiusMeters * levelSevenGrid.cellSolidAnglesSteradians[cellIndex];
        signedFloatBakedVolume += static_cast<double>(reliefMeters) * cellArea;
        absoluteFloatBakedVolume += std::abs(static_cast<double>(reliefMeters)) * cellArea;
    }

    const double transferVolumeRelativeError =
        absoluteTransferVolume > 0.0 ? std::abs(signedTransferVolume) / absoluteTransferVolume : 1.0;
    const double floatBakedVolumeRelativeError =
        absoluteFloatBakedVolume > 0.0 ? std::abs(signedFloatBakedVolume) / absoluteFloatBakedVolume : 1.0;
    const double bakedBasinAspectRatio = (excavationWeightSum > 0.0 && crossrangeExcavationMoment > 0.0)
                                             ? std::sqrt(downrangeExcavationMoment / crossrangeExcavationMoment)
                                             : 0.0;

    requireSimulationCondition(
        failures,
        bakedBasinAspectRatio > 1.5 && transferVolumeRelativeError < 1.0e-12 && floatBakedVolumeRelativeError < 1.0e-8,
        "Resolved grazing L=7 basin bakes elliptically along impact azimuth (>1.5x) with <1e-8 volume error");

    // P0-3: Single continuous Brown (2002) x Neukum (2001) flux across 0.5 m -> 12 m -> 220 m -> 2.2 km -> 30 km.
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double localBandCount = integrateExpectedProjectileImpactCount(0.5, minimumExplicitBolideDiameterMeters, 0.0,
                                                                         oneMegayearSeconds, planetRadiusMeters);
    const double macroBandCount = integrateExpectedMacroImpactCount(0.0, oneMegayearSeconds, planetRadiusMeters);
    const double combinedBandCount = integrateExpectedProjectileImpactCount(
        0.5, maximumExplicitBolideDiameterMeters, 0.0, oneMegayearSeconds, planetRadiusMeters);
    const double fluxContinuityRelativeError =
        std::abs((localBandCount + macroBandCount) - combinedBandCount) / std::max(combinedBandCount, 1.0);
    const double fluxLeftOfJoin = evaluateProjectileDifferentialFluxPerMeterPerSecond(
        minimumExplicitBolideDiameterMeters * (1.0 - 1.0e-6), 0.0, planetRadiusMeters);
    const double fluxRightOfJoin = evaluateProjectileDifferentialFluxPerMeterPerSecond(
        minimumExplicitBolideDiameterMeters * (1.0 + 1.0e-6), 0.0, planetRadiusMeters);
    const double joinFluxRatio = fluxLeftOfJoin / std::max(fluxRightOfJoin, 1.0e-30);
    const double modernTwoTwentyMeterPerMegayear = integrateExpectedProjectileImpactCount(
        220.0, maximumExplicitBolideDiameterMeters, 4.5e9 * chronology::secondsPerJulianYear,
        4.501e9 * chronology::secondsPerJulianYear, planetRadiusMeters);
    requireSimulationCondition(failures,
                               fluxContinuityRelativeError < 1.0e-12 && std::abs(joinFluxRatio - 1.0) < 1.0e-4 &&
                                   modernTwoTwentyMeterPerMegayear > 10.0 && modernTwoTwentyMeterPerMegayear < 30.0,
                               "Unified impact flux is strictly continuous across 0.5 m -> 12 m -> 220 m -> 2.2 km -> "
                               "30 km (zero 1200x cliff)");

    // P0-12: Oblique grazing crater at 60 deg latitude has true spherical tangent aspect <= 2.5 and no crossrange
    // oversteepening (crossrange peak slope <= circular peak slope).
    const double sixtyDegreesRadians = std::numbers::pi / 3.0;
    const core::Vector3Double sixtyLatCenter =
        core::normalizeVector({std::cos(sixtyDegreesRadians), std::sin(sixtyDegreesRadians), 0.0});
    const auto sixtyLatDims = computeVolumeConservingCraterDimensions(10'000.0, 9.81);
    ImpactCraterRecord sixtyLatGrazing{
        .centerDirectionX = static_cast<float>(sixtyLatCenter.coordinateX),
        .centerDirectionY = static_cast<float>(sixtyLatCenter.coordinateY),
        .centerDirectionZ = static_cast<float>(sixtyLatCenter.coordinateZ),
        .rimRadiusMeters = static_cast<float>(sixtyLatDims.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(sixtyLatDims.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(sixtyLatDims.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(sixtyLatDims.centralUpliftHeightMeters),
        .complexityBlend = static_cast<float>(sixtyLatDims.complexityBlend),
        .impactAngleRadians = static_cast<float>(6.0 * std::numbers::pi / 180.0),
        .impactAzimuthRadians = 0.0F, // Pure east-west along 60 deg parallel where 1/cos(lat) = 2x if broken.
    };
    const auto sixtyLatGeometry = prepareObliqueCraterGeometry(sixtyLatGrazing);
    const double sixtyLatAspectRatio = sixtyLatGeometry.semiMajorAxisMeters / sixtyLatGeometry.semiMinorAxisMeters;
    ImpactCraterRecord circularReference = sixtyLatGrazing;
    circularReference.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
    double peakCircularSlope = 0.0;
    double peakGrazingCrossSlope = 0.0;
    for (int sampleStep = 1; sampleStep < 100; ++sampleStep) {
        const double fraction = static_cast<double>(sampleStep) / 100.0;
        const auto circularSample =
            evaluateImpactCraterProfile(circularReference, fraction * sixtyLatDims.rimRadiusMeters);
        const auto grazingCrossSample = evaluateObliqueImpactCraterProfileWithGeometry(
            sixtyLatGrazing, sixtyLatGeometry, 0.0, fraction * sixtyLatGeometry.semiMinorAxisMeters);
        peakCircularSlope = std::max(peakCircularSlope, std::abs(circularSample.radialSlopeMetersPerMeter));
        peakGrazingCrossSlope =
            std::max(peakGrazingCrossSlope, std::abs(grazingCrossSample.crossrangeSlopeMetersPerMeter));
    }
    requireSimulationCondition(
        failures,
        sixtyLatAspectRatio <= 2.5 && sixtyLatAspectRatio > 1.0 &&
            peakGrazingCrossSlope <= peakCircularSlope * (1.0 + 1.0e-6),
        "Oblique grazing crater at 60 deg latitude keeps aspect <= 2.5:1 with zero crossrange oversteepening");

    // P0-4: Strict shock energy partition (impactMeltEnthalpy + residualShockHeat == shockThermalEnergy).
    const BolideSpeciesCatalog partitionSpeciesCatalog =
        resolveBolideSpeciesCatalog(thermodynamics::defaultComponentLaws());
    const double testBolideDiameter = 8'000.0;
    const double testBolideMass =
        3300.0 * (std::numbers::pi / 6.0) * testBolideDiameter * testBolideDiameter * testBolideDiameter;
    const PhysicalBolideImpactEvent partitionBolide{
        .impactTimeSeconds = 100.0,
        .impactDirectionUnit = {0.0, 1.0, 0.0},
        .projectileMassKilograms = testBolideMass,
        .projectileDensityKilogramsPerCubicMeter = 3300.0,
        .projectileSpeciesKey = partitionSpeciesCatalog.silicateChondriticSpeciesKey,
        .impactSpeedMetersPerSecond = 20'000.0,
        .impactAngleRadians = 0.35 * std::numbers::pi,
        .kineticEnergyJoules = 0.5 * testBolideMass * 20'000.0 * 20'000.0,
    };
    const LocalImpactTargetProperties partitionTarget{
        .surfaceGravityMetersPerSecondSquared = 9.81,
        .escapeVelocityMetersPerSecond = 11'186.0,
        .planetRadiusMeters = planetRadiusMeters,
        .targetDensityKilogramsPerCubicMeter = 2950.0,
        .surfaceSkinTemperatureKelvin = 290.0,
        .structuralSolidusTemperatureKelvin = 1320.0,
        .structuralLiquidusTemperatureKelvin = 1580.0,
        .targetSpecificHeatJoulesPerKilogramKelvin = 1250.0,
        .targetLatentHeatJoulesPerKilogram = 4.5e5,
    };
    const auto partitionResponse = computeBolideImpactResponse(partitionBolide, partitionTarget);
    const double partitionRelativeError =
        std::abs((partitionResponse.impactMeltEnthalpyJoules + partitionResponse.residualShockHeatEnergyJoules) -
                 partitionResponse.shockThermalEnergyJoules) /
        std::max(partitionResponse.shockThermalEnergyJoules, 1.0);
    requireSimulationCondition(
        failures,
        partitionResponse.impactMeltEnthalpyJoules > 0.0 && partitionResponse.residualShockHeatEnergyJoules > 0.0 &&
            partitionRelativeError < 1.0e-12,
        "Shock thermal energy strictly partitions into melt enthalpy + residual heat (zero 165% double counting)");

    if (currentTest.verbose) {
        std::printf("[crustalImpacts] 4G-5 oblique audit: shoemakerGrazing=%.4f grazingRatio=%.3f "
                    "grazingVol2D=%.2e grazingGauss=%.2e grazingModInt=%.2e obliqueRatio=%.3f "
                    "obliqueDown/Up=%.2f obliqueEdge=%.2e m ejectaStep92=%.2e m L7BasinAspect=%.3f "
                    "L7TransferVolErr=%.2e L7FloatVolErr=%.2e\n",
                    grazingFraction, grazingAxisRatio, grazingTwoDimensionalVolumeError, grazingGaussRelativeError,
                    grazingModulationResidual, obliqueAxisRatio,
                    obliqueDownrangeElevation / std::max(obliqueUprangeElevation, 1.0e-9),
                    worstObliqueBuriedOuterEdgeStepMeters, ejectaJumpAcrossNinetyTwo, bakedBasinAspectRatio,
                    transferVolumeRelativeError, floatBakedVolumeRelativeError);
    }
}

} // namespace derivean::simulation::test
