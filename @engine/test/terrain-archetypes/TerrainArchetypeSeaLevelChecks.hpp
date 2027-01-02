#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetSample.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "sandbox-planet/fn/BuildSandboxPlanetColumns.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "terrain-archetypes/TerrainArchetypeBoundaryChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeSeaLevelParityChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeTestHelpers.hpp"
#include "terrain-archetypes/fn/BuildPlanetArchetypeCatalog.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeFluidFast.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeThreeDimensionalFast.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "terrain-archetypes/fn/InternalArchetypeCatalogScoring.hpp"
#include "terrain-archetypes/fn/InternalSeaLevelReference.hpp"
#include "terrain-archetypes/fn/ResolveArchetypeGeologicalStackRecipe.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <memory>
#include <numbers>
#include <string>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifySeaLevelTranslationInvarianceAndBoundaries(
    const simulation::planetColumns::PlanetColumns& dryBaseColumns, core::WorkQueue& fourThreadQueue) {
    using namespace sandboxPlanet;
    using namespace terrainArchetypes;

    constexpr double datumShiftMeters = 2'500.0;

    // 1. Dry planet graceful degradation: zero liquid ocean => seaLevelReferenceMeters == 0.0.
    auto dryPlanet = std::make_shared<simulation::planetColumns::PlanetColumns>(dryBaseColumns);
    dryPlanet->waterMassKilograms.assign(dryPlanet->columnCount(), 0.0);
    dryPlanet->elevationMeters.assign(dryPlanet->columnCount(), 850.0);
    const double drySeaLevelMeters =
        terrainArchetypes::detail::computePlanetColumnsSeaLevelReferenceMeters(*dryPlanet, &fourThreadQueue);
    const WorldArchetypeContext dryContext = buildWorldArchetypeContextFromPlanetColumn(*dryPlanet, 0U);
    if (drySeaLevelMeters != 0.0 || dryContext.seaLevelReferenceMeters != 0.0 ||
        std::abs(terrainArchetypes::detail::computeElevationAboveSeaLevelMeters(dryContext) - 850.0) > 1.0e-9) {
        std::fprintf(stderr, "[FAIL] SeaLevelChecks: dry planet sea level must remain 0.0 (got %.3f)\n",
                     drySeaLevelMeters);
        return false;
    }

    // 2. Shift ALL column elevations + sea level by +2,500 m on an L5 multi-archetype planet and verify exact
    //    catalog, archetype-weight, pin-score, local-feature, and geological-stack-recipe translation invariance.
    planetRun::Configuration configuration{};
    configuration.seed = defaultSandboxPlanetSeed;
    configuration.surfaceRefinements = 5U;
    configuration.stepCount = defaultSandboxStepCount;
    configuration.targetStep = defaultSandboxStepCount;
    configuration.potentialTemperatureKelvin = defaultSandboxMantlePotentialTemperatureKelvin;
    configuration.initializationMode = planetRun::PlanetInitializationMode::SandboxShowcase;
    const auto baselineBuilt =
        buildSandboxPlanetColumns(planetRun::toPlanetParameters(configuration), &fourThreadQueue);
    if (!baselineBuilt) {
        std::fprintf(stderr, "[FAIL] SeaLevelChecks: buildSandboxPlanetColumns(L4) failed\n");
        return false;
    }
    const auto& baselineColumns = *baselineBuilt;
    auto shiftedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baselineColumns);
    for (double& elevationMeters : shiftedColumns->elevationMeters) {
        elevationMeters += datumShiftMeters;
    }

    const double baselineSeaLevelMeters =
        terrainArchetypes::detail::computePlanetColumnsSeaLevelReferenceMeters(baselineColumns, &fourThreadQueue);
    const double shiftedSeaLevelMeters =
        terrainArchetypes::detail::computePlanetColumnsSeaLevelReferenceMeters(*shiftedColumns, &fourThreadQueue);
    if (std::abs(baselineSeaLevelMeters) > 1.0e-9 || std::abs(shiftedSeaLevelMeters - datumShiftMeters) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] SeaLevelChecks: datum mismatch (base=%.4f shifted=%.4f)\n", baselineSeaLevelMeters,
                     shiftedSeaLevelMeters);
        return false;
    }

    const PlanetArchetypeCatalog baselineCatalog =
        buildPlanetArchetypeCatalog(baselineColumns, {}, {}, &fourThreadQueue);
    const PlanetArchetypeCatalog shiftedCatalogFour =
        buildPlanetArchetypeCatalog(*shiftedColumns, {}, {}, &fourThreadQueue);
    const PlanetArchetypeCatalog shiftedCatalogSingle = buildPlanetArchetypeCatalog(*shiftedColumns, {}, {}, nullptr);
    if (!(shiftedCatalogFour == shiftedCatalogSingle) || shiftedCatalogFour.fallbackColumnCount != 0U ||
        baselineCatalog.fallbackColumnCount != 0U) {
        std::fprintf(stderr, "[FAIL] SeaLevelChecks: shifted catalog 1T==4T or zero-fallback invariant failed\n");
        return false;
    }
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const std::size_t slot = archetypeIdentifierIndex(identifier);
        const auto& baseSummary = baselineCatalog.summaries[slot];
        const auto& shiftedSummary = shiftedCatalogFour.summaries[slot];
        if (baseSummary.columnCount != shiftedSummary.columnCount || baseSummary.pinCount != shiftedSummary.pinCount) {
            std::fprintf(stderr, "[FAIL] SeaLevelChecks: shifted count mismatch for %s (base=%u shifted=%u)\n",
                         std::string(archetypeIdentifierStableKey(identifier)).c_str(), baseSummary.columnCount,
                         shiftedSummary.columnCount);
            return false;
        }
        if (identifier != ArchetypeIdentifier::Fallback && identifier != ArchetypeIdentifier::MoltenSilicateOcean &&
            (shiftedSummary.columnCount == 0U || shiftedSummary.pinCount == 0U)) {
            std::fprintf(stderr, "[FAIL] SeaLevelChecks: shifted planet missing archetype %s\n",
                         std::string(archetypeIdentifierStableKey(identifier)).c_str());
            return false;
        }
    }
    if (baselineCatalog.pins.size() != shiftedCatalogFour.pins.size()) {
        std::fprintf(stderr, "[FAIL] SeaLevelChecks: shifted pin count mismatch\n");
        return false;
    }
    for (std::size_t pinIndex = 0U; pinIndex < baselineCatalog.pins.size(); ++pinIndex) {
        const auto& basePin = baselineCatalog.pins[pinIndex];
        const auto& shiftedPin = shiftedCatalogFour.pins[pinIndex];
        if (basePin.identifier != shiftedPin.identifier || basePin.columnIndex != shiftedPin.columnIndex ||
            std::abs(basePin.elevationMeters - shiftedPin.elevationMeters) > 1.0e-6) {
            std::fprintf(stderr, "[FAIL] SeaLevelChecks: shifted pin %zu mismatch\n", pinIndex);
            return false;
        }
    }

    // 3. Verify PlanetarySurfaceRelief direct sampler (with and without processFields & DirectColumnTriangleCache),
    //    local feature elevation/matter, and resolved geological stack recipes are all datum-shift invariant.
    auto baseSample = std::make_shared<planetRun::PlanetSample>();
    baseSample->columns = std::make_shared<const simulation::planetColumns::PlanetColumns>(baselineColumns);
    auto shiftedSample = std::make_shared<planetRun::PlanetSample>();
    shiftedSample->columns = shiftedColumns;
    planetRun::Snapshot baseSnapshot{};
    baseSnapshot.sample = baseSample;
    baseSnapshot.planetSeed = baselineColumns.parameters.seed;
    planetRun::Snapshot shiftedSnapshot{};
    shiftedSnapshot.sample = shiftedSample;
    shiftedSnapshot.planetSeed = shiftedColumns->parameters.seed;
    const auto baseReliefData =
        surfaceExplorer::buildAuthoritativeCrustalReliefData(baseSnapshot, &fourThreadQueue, true, true);
    const auto shiftedReliefData =
        surfaceExplorer::buildAuthoritativeCrustalReliefData(shiftedSnapshot, &fourThreadQueue, true, true);
    auto shiftedNoProcessRelief = shiftedReliefData.relief;
    shiftedNoProcessRelief.processFields.valid = false;
    DirectColumnTriangleCache triangleCache{};

    for (const SandboxIslandDescriptor& descriptor : sandboxIslandDescriptors) {
        if (descriptor.useTransitionStrip) {
            continue;
        }
        const double latitudeDegrees = descriptor.centerLatitudeRadians * (180.0 / std::numbers::pi);
        const double longitudeDegrees = descriptor.centerLongitudeRadians * (180.0 / std::numbers::pi);
        const core::Vector3Double direction =
            simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees);
        std::uint32_t baseHint = std::numeric_limits<std::uint32_t>::max();
        std::uint32_t shiftedHint = std::numeric_limits<std::uint32_t>::max();
        std::uint32_t cachedHint = std::numeric_limits<std::uint32_t>::max();
        std::uint32_t uncachedHint = std::numeric_limits<std::uint32_t>::max();
        const WorldArchetypeContext baseContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            baseReliefData.relief, direction, baseReliefData.relief.referenceRadiusMeters, baseHint);
        const WorldArchetypeContext shiftedContext = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            shiftedReliefData.relief, direction, shiftedReliefData.relief.referenceRadiusMeters, shiftedHint);
        const WorldArchetypeContext cachedNoProcess = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            shiftedNoProcessRelief, direction, shiftedNoProcessRelief.referenceRadiusMeters, cachedHint, nullptr,
            nullptr, nullptr, {}, &triangleCache);
        const WorldArchetypeContext uncachedNoProcess = sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            shiftedNoProcessRelief, direction, shiftedNoProcessRelief.referenceRadiusMeters, uncachedHint);

        if (!(cachedNoProcess == uncachedNoProcess) ||
            std::abs(shiftedContext.seaLevelReferenceMeters - datumShiftMeters) > 1.0e-5 ||
            std::abs(cachedNoProcess.seaLevelReferenceMeters - datumShiftMeters) > 1.0e-5) {
            std::fprintf(stderr, "[FAIL] SeaLevelChecks: direct relief sea level cache parity failed\n");
            return false;
        }

        WorldArchetypeContext pureShiftedContext = baseContext;
        pureShiftedContext.seaLevelReferenceMeters += datumShiftMeters;
        pureShiftedContext.elevationMeters += datumShiftMeters;
        pureShiftedContext.solidSeabedElevationMeters += datumShiftMeters;
        pureShiftedContext.waterSurfaceReferenceElevationMeters += datumShiftMeters;
        pureShiftedContext.worldPositionMeters = makeRadialQueryPosition(pureShiftedContext, 0.0);

        const RegionalArchetypeWeights baseWeights = evaluateRegionalArchetype(baseContext);
        const RegionalArchetypeWeights pureShiftedWeights = evaluateRegionalArchetype(pureShiftedContext);
        const RegionalArchetypeWeights reliefShiftedWeights = evaluateRegionalArchetype(shiftedContext);
        const ResolvedGeologicalStackRecipe baseRecipe =
            resolveArchetypeGeologicalStackRecipe(baseWeights.primaryIdentifier, baseContext, baseWeights);
        const ResolvedGeologicalStackRecipe shiftedRecipe = resolveArchetypeGeologicalStackRecipe(
            pureShiftedWeights.primaryIdentifier, pureShiftedContext, pureShiftedWeights);
        const ArchetypeLandCornerElevationSample baseCorner =
            evaluateArchetypeLandCornerElevationSample(baseContext.unitDirection, baseContext, baseWeights, 1.0, 1.0);
        const ArchetypeLandCornerElevationSample shiftedCorner = evaluateArchetypeLandCornerElevationSample(
            pureShiftedContext.unitDirection, pureShiftedContext, pureShiftedWeights, 1.0, 1.0);
        const ArchetypeFluidSample baseFluid =
            evaluateTerrestrialArchetypeFluidFast(baseContext.worldPositionMeters, baseContext, baseWeights, 1.0, 64);
        const ArchetypeFluidSample shiftedFluid = evaluateTerrestrialArchetypeFluidFast(
            pureShiftedContext.worldPositionMeters, pureShiftedContext, pureShiftedWeights, 1.0, 64);
        const double baseScore = terrainArchetypes::detail::computeRepresentativeColumnScore(baseContext, baseWeights);
        const double shiftedScore =
            terrainArchetypes::detail::computeRepresentativeColumnScore(pureShiftedContext, pureShiftedWeights);

        const double elevationToleranceMeters = descriptor.targetArchetype == ArchetypeIdentifier::LiquidWaterOcean
                                                    ? (2.0 * seabedMicroReliefAmplitudeMeters + 1.0e-6)
                                                    : 1.0e-6;
        const double elevationShiftErrorMeters =
            std::abs((shiftedCorner.solidBedElevationMeters - datumShiftMeters) - baseCorner.solidBedElevationMeters);
        const bool fluidSurfaceInvariant =
            !baseFluid.hasFluid ||
            (shiftedFluid.hasFluid && std::abs(baseFluid.fluidDepthMeters - shiftedFluid.fluidDepthMeters) <= 1.0e-6 &&
             std::abs((shiftedFluid.fluidSurfaceElevationMeters - datumShiftMeters) -
                      baseFluid.fluidSurfaceElevationMeters) <= 1.0e-6);

        if (baseWeights.primaryIdentifier != descriptor.targetArchetype ||
            pureShiftedWeights.primaryIdentifier != baseWeights.primaryIdentifier ||
            reliefShiftedWeights.primaryIdentifier != baseWeights.primaryIdentifier ||
            pureShiftedWeights.weights != baseWeights.weights || !(baseRecipe.recipe == shiftedRecipe.recipe) ||
            std::abs(baseScore - shiftedScore) > 1.0e-12 || !baseCorner.valid || !shiftedCorner.valid ||
            elevationShiftErrorMeters > elevationToleranceMeters || !fluidSurfaceInvariant ||
            baseWeights.isFallback != pureShiftedWeights.isFallback) {
            std::fprintf(stderr,
                         "[FAIL] SeaLevelChecks: +2500m invariance failed for %s (base=%s pure=%s relief=%s "
                         "weightsEqual=%d recipeEqual=%d scoreDifference=%.3e elevationShiftError=%.3e "
                         "fluidInvariant=%d fallbackEqual=%d)\n",
                         std::string(archetypeIdentifierStableKey(descriptor.targetArchetype)).c_str(),
                         std::string(archetypeIdentifierStableKey(baseWeights.primaryIdentifier)).c_str(),
                         std::string(archetypeIdentifierStableKey(pureShiftedWeights.primaryIdentifier)).c_str(),
                         std::string(archetypeIdentifierStableKey(reliefShiftedWeights.primaryIdentifier)).c_str(),
                         static_cast<int>(pureShiftedWeights.weights == baseWeights.weights),
                         static_cast<int>(baseRecipe.recipe == shiftedRecipe.recipe),
                         std::abs(baseScore - shiftedScore), elevationShiftErrorMeters,
                         static_cast<int>(fluidSurfaceInvariant),
                         static_cast<int>(baseWeights.isFallback == pureShiftedWeights.isFallback));
            return false;
        }
    }

    return verifyZeroFallbackBoundaryTransitions(2'524.0) &&
           verifyPerchedUplandLakeZeroUlpDatumParity(dryBaseColumns, fourThreadQueue);
}

} // namespace derivean::engine::test::detail
