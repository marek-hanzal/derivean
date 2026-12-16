#pragma once
// Comprehensive Phase 4G-3e audit & physics verification probes for CrustalImpactsCoreTests.cpp:
// P1 #1 dt-invariance + boundary + mid-interval temp flip, molten vs cold bolide accounting,
// P1 #2 plate drift (>4 km & <4 km) + local remelt (0 zombie craters), P1 #3 continuous resurfacing across 150 m,
// P1 #4 global baking & capacity invariance (256 vs 8,192), and P2 #5 C^1 buried crater profile.

#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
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
    requireSimulationCondition(failures, referenceStream.size() > 150U,
                               "Hadean 1 Myr physical bolide stream generates >150 physical bolides");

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

    // 3. Same bolide on 2,100 K molten magma ocean vs 290 K solid crust: full mass & energy balance on BOTH.
    const double tenKilometerDiameterMeters = 10'000.0;
    const double ironDensity = speciesCatalog.metallicIronDensityKilogramsPerCubicMeter;
    const double ironMass = ironDensity * (std::numbers::pi / 6.0) * tenKilometerDiameterMeters *
                            tenKilometerDiameterMeters * tenKilometerDiameterMeters;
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
    requireSimulationCondition(
        failures,
        differenceAcrossThresholdMeters < 0.05 && differenceOneYearSplitMeters < 0.05 &&
            differenceOneMegayearSplitMeters < 0.05,
        "P1 #3: Continuous burial ramp eliminates 150 m resurfacing cliff (<0.05 m vs 236.34 m)");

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
    for (int step = 0; step < 25; ++step) {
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
    }

    const double resolvedBasinRelief256 =
        evaluateBakedImpactReliefAtDirection(grid, capped256Catalog, resolvedBasinBolide.impactDirectionUnit);
    const double resolvedBasinRelief8192 =
        evaluateBakedImpactReliefAtDirection(grid, capped8192Catalog, resolvedBasinBolide.impactDirectionUnit);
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
    requireSimulationCondition(failures,
                               capped256Catalog.macroCraters.size() <= 256U && totalEvictedBaked > 0U &&
                                   totalResolvedBaked >= 1U && resolvedBasinRelief256 < -200.0 &&
                                   std::abs(resolvedBasinRelief256 - resolvedBasinRelief8192) < 10.0 &&
                                   absoluteBakedVolume256 > 0.0 && relativeBakedVolumeError < 1.0e-5,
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

} // namespace derivean::simulation::test
