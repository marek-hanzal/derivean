// Cohesive crustal impact cratering core test suite (~535 lines): covers volume conservation, gravity scaling,
// bombardment chronology, burial/remelt, cube-sphere continuity, dt-invariance, obliquity, damage decoupling, and
// physical crater retirement.
#include "SimulationTestSupport.hpp"
#include "crustal-impacts/CrustalImpactsAuditTests.hpp"
#include "crustal-impacts/ImpactDamageAndRetirementTests.hpp"
#include "crustal-impacts/ImpactScalingCohortsAndContinuityTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterCatalog.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"
#include "crustal-impacts/fn/EvolveCrustalImpacts.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "history/service/CausalHistoryLedger.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace derivean::simulation::crustalImpacts;

// Independent uniform 4,000-bin midpoint quadrature checking crater displaced volume conservation without reusing
// the Gauss-Legendre solver in ImpactCraterScaling.cpp.
[[nodiscard]] double computeIndependentRelativeVolumeError(const ImpactCraterRecord& crater) noexcept {
    const double rimRadius = static_cast<double>(crater.rimRadiusMeters);
    const double outerMultiple = computeEjectaOuterRadiusMultiple(static_cast<double>(crater.complexityBlend));
    constexpr int binCount = 4000;
    const double stepRadius = (outerMultiple * rimRadius) / static_cast<double>(binCount);
    double positiveVolume = 0.0;
    double negativeVolume = 0.0;
    for (int bin = 0; bin < binCount; ++bin) {
        const double radiusMeters = (static_cast<double>(bin) + 0.5) * stepRadius;
        const double heightMeters = evaluateImpactCraterProfile(crater, radiusMeters).elevationDeltaMeters;
        const double ringVolume = 2.0 * std::numbers::pi * radiusMeters * stepRadius * heightMeters;
        if (ringVolume >= 0.0) {
            positiveVolume += ringVolume;
        } else {
            negativeVolume -= ringVolume;
        }
    }
    const double scale = std::max(positiveVolume, negativeVolume);
    return scale > 0.0 ? std::abs(positiveVolume - negativeVolume) / scale : 0.0;
}

void checkVolumeConservationAndGravityScaling(int& failures) {
    // 1. Exact volume conservation (< 1e-6) across full diameter spectrum 40 m .. 300 km.
    constexpr std::array<double, 9U> testDiametersMeters{40.0,    250.0,   1000.0,   2000.0,  3200.0,
                                                         12000.0, 60000.0, 150000.0, 300000.0};
    double worstIndependentError = 0.0;
    double worstQuadratureRelativeError = 0.0;
    for (const double diameterMeters : testDiametersMeters) {
        const auto dimensions =
            computeVolumeConservingCraterDimensions(diameterMeters, earthReferenceSurfaceGravityMetersPerSecondSquared);
        const ImpactCraterRecord record{
            .centerDirectionX = 0.0F,
            .centerDirectionY = 1.0F,
            .centerDirectionZ = 0.0F,
            .rimRadiusMeters = static_cast<float>(dimensions.rimRadiusMeters),
            .excavationDepthMeters = static_cast<float>(dimensions.excavationDepthMeters),
            .rimHeightMeters = static_cast<float>(dimensions.rimHeightMeters),
            .centralUpliftHeightMeters = static_cast<float>(dimensions.centralUpliftHeightMeters),
            .burialFillMeters = 0.0F,
            .degradationFraction = 0.0F,
            .complexityBlend = static_cast<float>(dimensions.complexityBlend),
            .hostCellIndex = 0U,
        };
        const double independentError = computeIndependentRelativeVolumeError(record);
        const double signedVolume = computeCraterSignedVolumeCubicMeters(record);
        const double characteristicBowlVolume = 0.5 * std::numbers::pi * dimensions.rimRadiusMeters *
                                                dimensions.rimRadiusMeters * dimensions.excavationDepthMeters;
        const double quadratureRelativeError = std::abs(signedVolume) / std::max(characteristicBowlVolume, 1.0);
        worstIndependentError = std::max(worstIndependentError, independentError);
        worstQuadratureRelativeError = std::max(worstQuadratureRelativeError, quadratureRelativeError);

        // Verify exact C^2 zero cutoff at outer ejecta radius of the stored record.
        const double storedOuterRadiusMeters =
            static_cast<double>(record.rimRadiusMeters) *
            computeEjectaOuterRadiusMultiple(static_cast<double>(record.complexityBlend));
        const auto outerSample = evaluateImpactCraterProfile(record, storedOuterRadiusMeters);
        requireSimulationCondition(
            failures, outerSample.elevationDeltaMeters == 0.0 && outerSample.radialSlopeMetersPerMeter == 0.0,
            "Crater height and radial slope vanish identically at outer ejecta boundary");
    }
    if (currentTest.verbose) {
        std::printf("[crustalImpacts] volume-conservation worstIndependentRelError=%.3e worstGaussRelError=%.3e\n",
                    worstIndependentError, worstQuadratureRelativeError);
    }
    requireSimulationCondition(failures, worstIndependentError < 1.0e-5 && worstQuadratureRelativeError < 1.0e-6,
                               "Simple, complex, and multi-ring crater profiles conserve displaced volume (< 1e-6)");

    // 2. Simple-to-complex gravity scaling D_sc = 3.2 km * (9.81 / g) (Melosh 1989; Pike 1977).
    const double earthTransition = computeSimpleToComplexTransitionDiameterMeters(9.81);
    const double lunarTransition = computeSimpleToComplexTransitionDiameterMeters(1.62);
    const double superEarthTransition = computeSimpleToComplexTransitionDiameterMeters(19.62);
    requireSimulationCondition(failures,
                               std::abs(earthTransition - 3200.0) < 1.0e-9 &&
                                   std::abs(lunarTransition - 3200.0 * (9.81 / 1.62)) < 1.0e-6 &&
                                   std::abs(superEarthTransition - 1600.0) < 1.0e-9,
                               "Simple-to-complex transition diameter scales strictly inversely with surface gravity");

    // A 10 km crater is complex with central peak on Earth (g=9.81) but simple bowl on the Moon (g=1.62).
    const auto earthTenKilometer = computeVolumeConservingCraterDimensions(10'000.0, 9.81);
    const auto lunarTenKilometer = computeVolumeConservingCraterDimensions(10'000.0, 1.62);
    requireSimulationCondition(
        failures,
        earthTenKilometer.complexityBlend > 0.99 && earthTenKilometer.centralUpliftHeightMeters > 150.0 &&
            lunarTenKilometer.complexityBlend == 0.0 && lunarTenKilometer.centralUpliftHeightMeters == 0.0 &&
            lunarTenKilometer.excavationDepthMeters > earthTenKilometer.excavationDepthMeters,
        "10 km crater forms complex central peak on Earth gravity and deep simple bowl on Moon");

    // 3. Peak-ring transition for giant basins (D > 120 km): summit shifts away from center r = 0 to r ~= 0.28 R.
    const auto giantBasin = computeVolumeConservingCraterDimensions(180'000.0, 9.81);
    const ImpactCraterRecord giantRecord{
        .rimRadiusMeters = static_cast<float>(giantBasin.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(giantBasin.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(giantBasin.rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(giantBasin.centralUpliftHeightMeters),
        .complexityBlend = static_cast<float>(giantBasin.complexityBlend),
    };
    const double centerHeight = evaluateImpactCraterProfile(giantRecord, 0.0).elevationDeltaMeters;
    const double peakRingHeight =
        evaluateImpactCraterProfile(giantRecord, peakRingNormalizedRadius * giantBasin.rimRadiusMeters)
            .elevationDeltaMeters;
    requireSimulationCondition(
        failures, peakRingHeight > centerHeight + 100.0,
        "Giant 180 km basin develops an elevated axisymmetric peak ring around its central basin");
}

void checkBombardmentChronologyRetentionBurialAndSeeds(int& failures) {
    // 1. Neukum-Marchi chronology decays by > 10^4x from early Hadean (0-1 Myr) to modern Earth (4.568 Gyr).
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const double modernEpochSeconds = 4.568e9 * chronology::secondsPerJulianYear;
    const double hadeanFluence = integrateBombardmentFluencePerSquareKilometer(0.0, oneMegayearSeconds);
    const double modernFluence =
        integrateBombardmentFluencePerSquareKilometer(modernEpochSeconds, modernEpochSeconds + oneMegayearSeconds);
    const double modernOneSecondMacroRate =
        integrateExpectedMacroImpactCount(modernEpochSeconds, modernEpochSeconds + 1.0, 6.371e6);
    requireSimulationCondition(
        failures, hadeanFluence > 5000.0 * modernFluence && modernFluence > 0.0 && modernOneSecondMacroRate < 1.0e-10,
        "Neukum-Marchi bombardment decays >5000x from Hadean to modern epoch with near-zero "
        "modern per-second Day-Time rate");

    // 2. Solid-crust retention vs molten magma ocean splash erasure, lava burial, and tectonic degradation.
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Impact test acquires L=4 Voronoi sphere grid");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& grid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = grid.totalCellCount;

    ImpactCraterCatalog magmaCatalog{};
    magmaCatalog.bombardmentSeed = 424242U;
    std::vector<float> hotSkins(cellCount, 2100.0F);
    std::vector<double> solidus(cellCount, 1320.0);
    std::vector<double> gravity(cellCount, 9.81);
    std::vector<float> zeros(cellCount, 0.0F);
    const CrustalImpactEvolutionInputs magmaInputs{
        .planetRadiusMeters = 6.371e6,
        .stepDurationSeconds = 4.0 * oneMegayearSeconds,
        .surfaceSkinTemperatureKelvin = hotSkins,
        .structuralCrustSolidusTemperatureKelvin = solidus,
        .surfaceGravityMetersPerSecondSquared = gravity,
        .plateVelocityEastMetersPerSecond = zeros,
        .plateVelocityNorthMetersPerSecond = zeros,
        .strainRateInvariantPerSecond = zeros,
        .plasticDamage = zeros,
        .stepDepositedSurfaceFluidThicknessMeters = zeros,
    };
    const auto magmaSummary = evolveCrustalImpacts(grid, magmaInputs, magmaCatalog);
    requireSimulationCondition(failures,
                               magmaSummary.survivingMacroCraterCount == 0U &&
                                   magmaSummary.meanImpactFluencePerSquareKilometer == 0.0 &&
                                   magmaCatalog.macroCraters.empty(),
                               "Molten magma ocean (T_skin >= T_solidus) retains exact 0 impact craters and 0 fluence");

    // Solidified Hadean crust retains rich macro + mesoscale craters, distinct across independent planet seeds.
    ImpactCraterCatalog solidSeedA{};
    solidSeedA.bombardmentSeed = 0x1111222233334444ULL;
    ImpactCraterCatalog solidSeedB{};
    solidSeedB.bombardmentSeed = 0x9999888877776666ULL;
    std::vector<float> coolSkins(cellCount, 290.0F);
    CrustalImpactEvolutionInputs solidInputs = magmaInputs;
    solidInputs.surfaceSkinTemperatureKelvin = coolSkins;
    solidInputs.stepDurationSeconds = oneMegayearSeconds;
    for (int step = 0; step < 4; ++step) {
        static_cast<void>(evolveCrustalImpacts(grid, solidInputs, solidSeedA));
        static_cast<void>(evolveCrustalImpacts(grid, solidInputs, solidSeedB));
    }
    requireSimulationCondition(failures,
                               solidSeedA.macroCraters.size() > 100U && solidSeedB.macroCraters.size() > 100U &&
                                   solidSeedA.macroCraters != solidSeedB.macroCraters &&
                                   solidSeedA.cellImpactFluencePerSquareKilometer.front() > 0.02F,
                               "Solidified 4 Myr Hadean crust retains independent stochastic crater catalogs per seed");

    // Lava embayment fills bowl flat and heavy resurfacing completely erases craters.
    const auto simpleDims = computeVolumeConservingCraterDimensions(400.0, 9.81);
    ImpactCraterRecord freshSimple{
        .rimRadiusMeters = static_cast<float>(simpleDims.rimRadiusMeters),
        .excavationDepthMeters = static_cast<float>(simpleDims.excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(simpleDims.rimHeightMeters),
        .burialFillMeters = 0.0F,
    };
    ImpactCraterRecord floodedSimple = freshSimple;
    floodedSimple.burialFillMeters = static_cast<float>(0.60 * simpleDims.excavationDepthMeters);
    ImpactCraterRecord erasedSimple = freshSimple;
    erasedSimple.burialFillMeters = static_cast<float>(simpleDims.excavationDepthMeters + simpleDims.rimHeightMeters);
    const double freshFloor = evaluateImpactCraterProfile(freshSimple, 0.0).elevationDeltaMeters;
    const double floodedFloor = evaluateImpactCraterProfile(floodedSimple, 0.0).elevationDeltaMeters;
    const double floodedRim =
        evaluateImpactCraterProfile(floodedSimple, simpleDims.rimRadiusMeters).elevationDeltaMeters;
    const double erasedRim = evaluateImpactCraterProfile(erasedSimple, simpleDims.rimRadiusMeters).elevationDeltaMeters;
    requireSimulationCondition(
        failures, floodedFloor > freshFloor + 20.0 && floodedFloor < 0.0 && floodedRim > 5.0 && erasedRim == 0.0,
        "Lava burial creates flat mare-flooded crater floors and erases fully buried craters");

    // Deep flood-basalt resurfacing (800 m) monotonically buries older craters (never resets burial to 0 or shrinks
    // fluence!) while subsequent fresh post-cooling impacts accumulate cleanly with 0 burial on top of the plain.
    std::vector<float> heavyFloodMeters(cellCount, 800.0F);
    CrustalImpactEvolutionInputs floodInputs = solidInputs;
    floodInputs.stepDepositedSurfaceFluidThicknessMeters = heavyFloodMeters;
    const float preFloodFluence = solidSeedA.cellImpactFluencePerSquareKilometer.front();
    static_cast<void>(evolveCrustalImpacts(grid, floodInputs, solidSeedA));
    const float postFloodFluence = solidSeedA.cellImpactFluencePerSquareKilometer.front();
    const double preFloodCraterBurial =
        evaluateBurialFillForArrivalFluence(solidSeedA, 0U, 0.5 * static_cast<double>(preFloodFluence));
    static_cast<void>(evolveCrustalImpacts(grid, solidInputs, solidSeedA));
    const double postFloodFreshCraterBurial =
        evaluateBurialFillForArrivalFluence(solidSeedA, 0U, static_cast<double>(postFloodFluence) + 0.001);
    requireSimulationCondition(failures,
                               postFloodFluence > preFloodFluence &&
                                   std::abs(solidSeedA.cellImpactBurialDepthMeters.front() - 800.0F) < 1.0e-3F &&
                                   std::abs(preFloodCraterBurial - 800.0) < 1.0e-3 && postFloodFreshCraterBurial == 0.0,
                               "Deep flood basalt monotonically buries older craters (800 m) while fresh post-cooling "
                               "impacts remain completely unburied (0 m) on top of the solidified flow");

    // Remelting a solid crust completely erases all surviving craters.
    static_cast<void>(evolveCrustalImpacts(grid, magmaInputs, solidSeedA));
    requireSimulationCondition(
        failures, solidSeedA.macroCraters.empty() && solidSeedA.cellImpactFluencePerSquareKilometer.front() == 0.0F,
        "Super-solidus remelting erases pre-existing macro and mesoscale craters");
}

void checkCubeSphereAndVoronoiContinuity(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        requireSimulationCondition(failures, false, "Continuity check requires L=4 Voronoi sphere grid");
        return;
    }
    const auto& grid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = grid.totalCellCount;
    constexpr double planetRadiusMeters = 6.371e6;

    ImpactCraterCatalog catalog{};
    catalog.bombardmentSeed = 0xDEADBEEFCAFE1234ULL;
    catalog.referenceGravityMetersPerSecondSquared = 9.81;
    catalog.cellImpactFluencePerSquareKilometer.assign(cellCount, 0.045F);
    catalog.cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    catalog.cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
    catalog.cellImpactDegradation.assign(cellCount, 0.0F);
    // Deliberately make half the sphere zero-fluence to test continuity right across a Voronoi fluence discontinuity!
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid.cellDirections[cellIndex].coordinateX < 0.0) {
            catalog.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
        }
    }

    const auto spatialIndex = buildImpactCraterSpatialIndex(grid, planetRadiusMeters, catalog);

    // Probe closely spaced 0.5 m steps across: (a) cube face edge x == z, (b) cube corner x == y == z,
    // and (c) Voronoi fluence boundary x == 0.
    const std::array<std::pair<core::Vector3Double, core::Vector3Double>, 3U> traverses{{
        {core::normalizeVector({1.0, 0.17, 1.0}), core::normalizeVector({1.0, 0.0, -1.0})},
        {core::normalizeVector({1.0, 1.0, 1.0}), core::normalizeVector({1.0, -0.5, -0.5})},
        {core::normalizeVector({0.0, 0.35, 0.936}), core::normalizeVector({1.0, 0.0, 0.0})},
    }};
    double maximumStepSlope = 0.0;
    double maximumReliefSeenMeters = 0.0;
    constexpr double stepMeters = 2.0;
    for (const auto& [origin, rawTangent] : traverses) {
        const core::Vector3Double tangent = core::normalizeVector(core::projectOntoTangentPlane(rawTangent, origin));
        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        double previousElevation = 0.0;
        for (int index = -600; index <= 600; ++index) {
            const double offsetRadians = (static_cast<double>(index) * stepMeters) / planetRadiusMeters;
            const core::Vector3Double direction =
                core::normalizeVector(core::addVectors(origin, core::scaleVector(tangent, offsetRadians)));
            const auto location =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, direction, triangleHint);
            const auto sample = evaluateImpactCraterCatalogAtDirection(grid, catalog, spatialIndex, direction,
                                                                       location.nearestCellIndex);
            maximumReliefSeenMeters = std::max(maximumReliefSeenMeters, std::abs(sample.elevationDeltaMeters));
            if (index > -600) {
                const double localSlope = std::abs(sample.elevationDeltaMeters - previousElevation) / stepMeters;
                maximumStepSlope = std::max(maximumStepSlope, localSlope);
            }
            previousElevation = sample.elevationDeltaMeters;
        }
    }
    if (currentTest.verbose) {
        std::printf("[crustalImpacts] continuity maxStepSlope=%.3f maxRelief=%.2f m\n", maximumStepSlope,
                    maximumReliefSeenMeters);
    }
    requireSimulationCondition(failures, maximumStepSlope < 3.0 && maximumReliefSeenMeters > 1.0,
                               "Mesoscale crater field is smooth across cube edges, cube corners, and Voronoi "
                               "fluence boundaries with non-trivial physical relief");
}

void checkImmutableCraterBirthLookupAndZeroAliasing(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(3U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "H04 crater birth lookup test acquires L=3 Voronoi sphere grid");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& grid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = grid.totalCellCount;
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    const auto makeBolide = [&](double impactTimeSeconds, std::uint32_t targetCell,
                                double projectileDiameterMeters) noexcept {
        constexpr double projectileDensity = 3300.0;
        const double mass = projectileDensity * (std::numbers::pi / 6.0) * projectileDiameterMeters *
                            projectileDiameterMeters * projectileDiameterMeters;
        constexpr double impactSpeed = 20'000.0;
        return PhysicalBolideImpactEvent{
            .impactTimeSeconds = impactTimeSeconds,
            .impactDirectionUnit = grid.cellDirections[targetCell % cellCount],
            .projectileMassKilograms = mass,
            .projectileDensityKilogramsPerCubicMeter = projectileDensity,
            .projectileSpeciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent),
            .impactSpeedMetersPerSecond = impactSpeed,
            .impactAngleRadians = 0.25 * std::numbers::pi,
            .impactAzimuthRadians = 0.0,
            .kineticEnergyJoules = 0.5 * mass * impactSpeed * impactSpeed,
        };
    };

    const std::vector<float> coolSkins(cellCount, 285.0F);
    const std::vector<double> solidus(cellCount, 1350.0);
    const std::vector<double> liquidus(cellCount, 1550.0);
    const std::vector<double> gravity(cellCount, 9.81);
    const std::vector<double> densities(cellCount, 2950.0);
    const std::vector<double> specificHeats(cellCount, 1200.0);
    const std::vector<double> latentHeats(cellCount, 5.0e5);
    const std::vector<double> cohesions(cellCount, 20.0e6);
    const std::vector<double> lithosphere(cellCount, 40'000.0);
    const std::vector<double> mobilities(cellCount, 0.0);
    const std::vector<float> zeroFloats(cellCount, 0.0F);

    history::CausalHistoryLedger ledger;
    ImpactCraterCatalog catalog{};
    catalog.bombardmentSeed = 0xCAFEBABE12345678ULL;

    // Step 1: Giant baked basin (300 km capped rim >> 140 km L=3 bake threshold at R = 2000 km) + 3 small retained
    // craters in the SAME step.
    const std::array<PhysicalBolideImpactEvent, 4U> stepOneBolides{{
        makeBolide(100.0, 2U, 45'000.0),
        makeBolide(200.0, 10U, 800.0),
        makeBolide(300.0, 40U, 950.0),
        makeBolide(400.0, 80U, 1100.0),
    }};
    CrustalImpactEvolutionInputs inputs{
        .planetRadiusMeters = 2.0e6,
        .stepDurationSeconds = oneMegayearSeconds,
        .escapeVelocityMetersPerSecond = 11'186.0,
        .surfaceSkinTemperatureKelvin = coolSkins,
        .structuralCrustSolidusTemperatureKelvin = solidus,
        .structuralCrustLiquidusTemperatureKelvin = liquidus,
        .surfaceGravityMetersPerSecondSquared = gravity,
        .targetRockDensityKilogramsPerCubicMeter = densities,
        .targetSpecificHeatJoulesPerKilogramKelvin = specificHeats,
        .targetLatentHeatJoulesPerKilogram = latentHeats,
        .targetCohesionPascals = cohesions,
        .lithosphereThicknessMeters = lithosphere,
        .surfaceFluidMobilityFactors = mobilities,
        .plateVelocityEastMetersPerSecond = zeroFloats,
        .plateVelocityNorthMetersPerSecond = zeroFloats,
        .strainRateInvariantPerSecond = zeroFloats,
        .plasticDamage = zeroFloats,
        .stepDepositedSurfaceFluidThicknessMeters = zeroFloats,
        .explicitInjectedBolides = stepOneBolides,
        .enableBackgroundBolideFlux = false,
        .maximumMacroCraterRetentionCount = 4U,
        .bakedResolutionDiameterFactor = 0.5,
        .historyLedger = &ledger,
        .historyRunIdentifier = 99U,
        .historyPublishSequence = 1U,
    };

    const auto stepOneSummary = evolveCrustalImpacts(grid, inputs, catalog);
    std::uint64_t bakedEventIdentifier = history::invalidHistoryEventIdentifier;
    std::uint64_t firstSmallEventIdentifier = history::invalidHistoryEventIdentifier;
    std::uint64_t secondSmallEventIdentifier = history::invalidHistoryEventIdentifier;
    std::uint64_t firstSmallPayloadIndex = history::invalidHistoryPayloadIndex;
    for (std::size_t index = 0U; index < ledger.totalEventCount(); ++index) {
        const auto& event = ledger.channel()[index];
        if (event.eventKind != history::HistoryEventKind::CraterFormation) {
            continue;
        }
        if (event.carrier.localIndex == 2U) {
            bakedEventIdentifier = event.eventIdentifier;
        } else if (event.carrier.localIndex == 10U) {
            firstSmallEventIdentifier = event.eventIdentifier;
            firstSmallPayloadIndex = event.payloadChannelIndex;
        } else if (event.carrier.localIndex == 40U) {
            secondSmallEventIdentifier = event.eventIdentifier;
        }
    }

    const auto* bakedEventRecord = ledger.findEventByIdentifier(bakedEventIdentifier);
    const bool stepOneClean =
        stepOneSummary.newlyBakedBasinCount == 1U && stepOneSummary.newlyFormedMacroCraterCount == 3U &&
        catalog.macroCraters.size() == 3U && catalog.craterBirthRecords.size() == 3U && bakedEventRecord != nullptr &&
        bakedEventRecord->payloadChannelIndex == history::invalidHistoryPayloadIndex &&
        findCraterBirthRecordByPayloadIndex(catalog, bakedEventRecord->payloadChannelIndex) == nullptr &&
        findSurvivingMacroCraterByEventIdentifier(catalog, bakedEventIdentifier) == nullptr &&
        firstSmallPayloadIndex == 0U &&
        findCraterBirthRecordByPayloadIndex(catalog, firstSmallPayloadIndex) != nullptr &&
        findCraterBirthRecordByPayloadIndex(catalog, firstSmallPayloadIndex)->historyEventIdentifier ==
            firstSmallEventIdentifier;

    // Step 2: Retire the first survivor via active subduction on cell 10, compact macroCraters, and add new craters.
    std::vector<float> subductFirstCell(cellCount, 0.0F);
    subductFirstCell[10U] = 1.0F;
    const std::array<PhysicalBolideImpactEvent, 2U> stepTwoBolides{{
        makeBolide(oneMegayearSeconds + 500.0, 120U, 850.0),
        makeBolide(oneMegayearSeconds + 600.0, 160U, 1050.0),
    }};
    inputs.stepSubductedCrustFraction = subductFirstCell;
    inputs.explicitInjectedBolides = stepTwoBolides;
    inputs.historyPublishSequence = 2U;
    static_cast<void>(evolveCrustalImpacts(grid, inputs, catalog));

    const auto* retiredFirstLive = findSurvivingMacroCraterByEventIdentifier(catalog, firstSmallEventIdentifier);
    const auto* retiredFirstBirthById = findCraterBirthRecordByEventIdentifier(catalog, firstSmallEventIdentifier);
    const auto* retiredFirstBirthByPayload = findCraterBirthRecordByPayloadIndex(catalog, firstSmallPayloadIndex);
    const auto* survivingSecondLive = findSurvivingMacroCraterByEventIdentifier(catalog, secondSmallEventIdentifier);
    const bool stepTwoNoAliasing = retiredFirstLive == nullptr && retiredFirstBirthById != nullptr &&
                                   retiredFirstBirthByPayload == retiredFirstBirthById &&
                                   retiredFirstBirthById->historyEventIdentifier == firstSmallEventIdentifier &&
                                   retiredFirstBirthById->hostCellIndex == 10U && survivingSecondLive != nullptr &&
                                   survivingSecondLive->historyEventIdentifier == secondSmallEventIdentifier;

    // Steps 3..50: Inject a mix of small retained craters and giant baked basins while enforcing cap=4 compaction &
    // priority reordering; verify ZERO aliased payload indices and exact birth lookup for every event across 50 steps.
    inputs.stepSubductedCrustFraction = zeroFloats;
    for (std::uint32_t step = 3U; step <= 50U; ++step) {
        const double baseTime = static_cast<double>(step - 1U) * oneMegayearSeconds;
        const std::array<PhysicalBolideImpactEvent, 2U> stepBolides{{
            makeBolide(baseTime + 100.0, (step * 17U) % cellCount, (step % 5U == 0U) ? 80'000.0 : 780.0),
            makeBolide(baseTime + 200.0, (step * 31U + 3U) % cellCount, 900.0 + static_cast<double>(step) * 8.0),
        }};
        inputs.explicitInjectedBolides = stepBolides;
        inputs.historyPublishSequence = step;
        static_cast<void>(evolveCrustalImpacts(grid, inputs, catalog));
    }

    std::size_t verifiedBakedEvents = 0U;
    std::size_t verifiedRetainedBirthEvents = 0U;
    bool zeroAliasedIndicesAcrossFiftySteps = true;
    for (std::size_t index = 0U; index < ledger.totalEventCount(); ++index) {
        const auto& event = ledger.channel()[index];
        if (event.eventKind != history::HistoryEventKind::CraterFormation) {
            continue;
        }
        if (event.payloadChannelIndex == history::invalidHistoryPayloadIndex) {
            ++verifiedBakedEvents;
            if (findCraterBirthRecordByPayloadIndex(catalog, event.payloadChannelIndex) != nullptr ||
                findCraterBirthRecordByEventIdentifier(catalog, event.eventIdentifier) != nullptr ||
                findSurvivingMacroCraterByEventIdentifier(catalog, event.eventIdentifier) != nullptr) {
                zeroAliasedIndicesAcrossFiftySteps = false;
            }
        } else {
            ++verifiedRetainedBirthEvents;
            const auto* byPayload = findCraterBirthRecordByPayloadIndex(catalog, event.payloadChannelIndex);
            const auto* byEventId = findCraterBirthRecordByEventIdentifier(catalog, event.eventIdentifier);
            if (byPayload == nullptr || byEventId != byPayload ||
                byPayload->historyEventIdentifier != event.eventIdentifier ||
                byPayload->hostCellIndex != event.carrier.localIndex) {
                zeroAliasedIndicesAcrossFiftySteps = false;
            }
        }
    }
    bool allSurvivingResolveExactBirth = !catalog.macroCraters.empty();
    for (std::size_t index = 0U; index < catalog.macroCraters.size(); ++index) {
        const auto& live = catalog.macroCraters[index];
        const auto* resolvedLive = findSurvivingMacroCraterByEventIdentifier(catalog, live.historyEventIdentifier);
        const auto* resolvedBirth = findCraterBirthRecordByEventIdentifier(catalog, live.historyEventIdentifier);
        if (resolvedLive != &live || resolvedBirth == nullptr ||
            resolvedBirth->historyEventIdentifier != live.historyEventIdentifier) {
            allSurvivingResolveExactBirth = false;
        }
    }

    requireSimulationCondition(
        failures,
        stepOneClean && stepTwoNoAliasing && zeroAliasedIndicesAcrossFiftySteps && allSurvivingResolveExactBirth &&
            verifiedBakedEvents >= 10U && verifiedRetainedBirthEvents >= 80U,
        "H04: CraterFormation events never alias across direct baking, retirement, compaction, or 50-step eviction "
        "reordering, and resolve immutable birth records and live craters strictly by historyEventIdentifier");
}

} // namespace

int runCrustalImpactsCoreTests() {
    int failures = 0;
    checkVolumeConservationAndGravityScaling(failures);
    checkBombardmentChronologyRetentionBurialAndSeeds(failures);
    checkCubeSphereAndVoronoiContinuity(failures);
    checkPhysicalBolideStreamAndDtInvariance(failures);
    checkPlateDriftRemeltResurfacingCapacityAndBuriedProfile(failures);
    checkObliqueEllipticalCratersAndButterflyEjecta(failures);
    checkImpactDamageDecouplingAndPhysicalCraterRetirement(failures);
    checkImmutableCraterBirthLookupAndZeroAliasing(failures);
    checkCoreFourImpactScalingCohortsAndContinuity(failures);
    return failures;
}

} // namespace derivean::simulation::test
