#pragma once

#include "planet-run/fn/CheckConfiguration.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "sandbox-planet/constant/SandboxPlanetLayout.hpp"
#include "sandbox-planet/fn/BuildSandboxPlanetColumns.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"
#include "terrain-archetypes/fn/EvaluateMicroClutterArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool validateMicroClutterRecords(
    const std::vector<terrainArchetypes::ArchetypeInstanceRecord>& records) noexcept {
    using namespace terrainArchetypes;
    for (const ArchetypeInstanceRecord& record : records) {
        const double normalLength = core::computeVectorLength(record.normalUnit);
        const bool albedoValid = std::isfinite(record.linearAlbedoRgb.r) && std::isfinite(record.linearAlbedoRgb.g) &&
                                 std::isfinite(record.linearAlbedoRgb.b) && record.linearAlbedoRgb.r >= 0.0f &&
                                 record.linearAlbedoRgb.r <= 1.0f && record.linearAlbedoRgb.g >= 0.0f &&
                                 record.linearAlbedoRgb.g <= 1.0f && record.linearAlbedoRgb.b >= 0.0f &&
                                 record.linearAlbedoRgb.b <= 1.0f;
        if (!core::finitePosition(record.positionMeters) || !core::finitePosition(record.normalUnit) ||
            std::abs(normalLength - 1.0) > 1.0e-5 || !std::isfinite(record.scaleMeters) || record.scaleMeters < 0.15f ||
            record.scaleMeters > 2.25f || !std::isfinite(record.yawRadians) || !std::isfinite(record.roughness) ||
            record.roughness < 0.05f || record.roughness > 1.0f || !std::isfinite(record.temperatureKelvin) ||
            record.temperatureKelvin < 50.0f || !albedoValid || record.categoryCode < 1U || record.categoryCode > 6U) {
            return false;
        }
        if (record.categoryCode == microClutterCategoryGroundVegetationTuft &&
            (record.scaleMeters < 0.179f || record.scaleMeters > 0.651f || record.roughness < 0.779f ||
             record.roughness > 0.921f)) {
            return false;
        }
        if (record.categoryCode == microClutterCategoryRoundedRiverBoulder &&
            (record.scaleMeters < 0.179f || record.scaleMeters > 1.551f || record.roughness < 0.219f ||
             record.roughness > 0.481f)) {
            return false;
        }
        if (record.categoryCode == microClutterCategoryAngularTalusBlock &&
            (record.scaleMeters < 0.179f || record.scaleMeters > 2.201f)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline terrainArchetypes::MicroClutterTileBounds makeMicroClutterTestTileBounds(
    const core::Vector3Double& direction, double westMeters, double northMeters, double edgeMeters) noexcept {
    core::Vector3Double eastTangent{};
    core::Vector3Double northTangent{};
    core::computeLocalEastNorthTangents(direction, eastTangent, northTangent);
    return terrainArchetypes::MicroClutterTileBounds{
        .chartOriginUnitDirection = direction,
        .chartEastUnit = eastTangent,
        .chartSouthUnit = core::scaleVector(northTangent, -1.0),
        .westMeters = westMeters,
        .northMeters = northMeters,
        .edgeMeters = edgeMeters,
        .planetRadiusMeters = terrainArchetypes::defaultPlanetRadiusMeters,
    };
}

// Verifies 1T == 4T bitwise determinism and multi-site LOD-0 16x16 m sculpted-tile instance counts across all Sandbox
// archetypes.
[[nodiscard]] inline bool verifySandboxMicroClutterDeterminismAndCoverage(core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;
    using namespace sandboxPlanet;

    planetRun::Configuration sandboxConfiguration{};
    sandboxConfiguration.seed = defaultSandboxPlanetSeed;
    sandboxConfiguration.surfaceRefinements = 4U;
    sandboxConfiguration.stepCount = defaultSandboxStepCount;
    sandboxConfiguration.targetStep = defaultSandboxStepCount;
    sandboxConfiguration.potentialTemperatureKelvin = defaultSandboxMantlePotentialTemperatureKelvin;
    sandboxConfiguration.initializationMode = planetRun::PlanetInitializationMode::SandboxShowcase;
    const auto builtSandbox =
        buildSandboxPlanetColumns(planetRun::toPlanetParameters(sandboxConfiguration), &fourThreadQueue);
    if (!builtSandbox) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeMicroClutterChecks: Sandbox L4 build failed\n");
        return false;
    }

    const ArchetypeLodContext nearLod{0U, 16.0, 20.0, 0.25, 0.04};
    std::vector<core::Vector3Double> probePositions;
    std::vector<WorldArchetypeContext> probeContexts;
    std::array<std::vector<std::uint32_t>, archetypeIdentifierCount> sampleColumnsByArchetype{};
    for (std::uint32_t columnIndex = 0U; columnIndex < builtSandbox->columnCount(); ++columnIndex) {
        const WorldArchetypeContext context = buildWorldArchetypeContextFromPlanetColumn(*builtSandbox, columnIndex);
        if (columnIndex % 5U == 0U) {
            probePositions.push_back(context.worldPositionMeters);
            probeContexts.push_back(context);
        }
        const RegionalArchetypeWeights weights = evaluateRegionalArchetype(context);
        const std::size_t slot = archetypeIdentifierIndex(weights.primaryIdentifier);
        if (sampleColumnsByArchetype[slot].size() < 4U &&
            (weights.primaryIdentifier != ArchetypeIdentifier::LiquidWaterOcean ||
             (context.waterDepthMeters > 2.0 && context.waterDepthMeters < 32.0))) {
            sampleColumnsByArchetype[slot].push_back(columnIndex);
        }
    }

    const auto batchStart = std::chrono::steady_clock::now();
    const auto singleThreadBatch =
        evaluateArchetypeHierarchyBatch(probePositions, probeContexts, {}, nearLod, {}, nullptr);
    const auto fourThreadBatch =
        evaluateArchetypeHierarchyBatch(probePositions, probeContexts, {}, nearLod, {}, &fourThreadQueue);
    const double batchMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - batchStart).count();
    if (singleThreadBatch != fourThreadBatch) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeMicroClutterChecks: 1T != 4T mismatch across Sandbox columns\n");
        return false;
    }

    // Evaluate 4 spread 16x16 m LOD-0 tiles per archetype column (spanning ridges, valleys, channels & scree aprons).
    std::array<std::array<std::size_t, 7U>, archetypeIdentifierCount> tileCountsByArchetype{};
    std::size_t totalEvaluatedTiles = 0U;
    const auto tileStart = std::chrono::steady_clock::now();
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const std::size_t slot = archetypeIdentifierIndex(identifier);
        for (const std::uint32_t columnIndex : sampleColumnsByArchetype[slot]) {
            const WorldArchetypeContext columnContext =
                buildWorldArchetypeContextFromPlanetColumn(*builtSandbox, columnIndex);
            for (const double offsetMeters : {0.0, 240.0, -310.0}) {
                const MicroClutterTileBounds bounds =
                    makeMicroClutterTestTileBounds(columnContext.unitDirection, offsetMeters, offsetMeters * 0.5, 16.0);
                const auto tileInstances = evaluateMicroClutterTileInstances(bounds, columnContext, nearLod);
                ++totalEvaluatedTiles;
                if (!validateMicroClutterRecords(tileInstances)) {
                    std::fprintf(stderr, "[FAIL] TerrainArchetypeMicroClutterChecks: invalid tile instance record\n");
                    return false;
                }
                for (const ArchetypeInstanceRecord& instance : tileInstances) {
                    ++tileCountsByArchetype[slot][instance.categoryCode];
                }
            }
        }
    }
    const double tileMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - tileStart).count();

    std::printf(
        "  [micro-clutter] Sandbox L4 %zu probes (1T==4T) in %.2f ms | %zu LOD-0 16m tiles in %.2f ms (%.3f ms/tile)\n",
        probeContexts.size(), batchMilliseconds, totalEvaluatedTiles, tileMilliseconds,
        totalEvaluatedTiles > 0U ? tileMilliseconds / static_cast<double>(totalEvaluatedTiles) : 0.0);
    for (const ArchetypeIdentifier identifier : orderedArchetypeIdentifiers) {
        const auto& row = tileCountsByArchetype[archetypeIdentifierIndex(identifier)];
        std::printf("    %-28s 1U=%4zu 2U=%4zu 3U=%4zu 4U=%4zu 5U=%4zu 6U=%4zu\n",
                    std::string(archetypeIdentifierStableKey(identifier)).c_str(), row[1U], row[2U], row[3U], row[4U],
                    row[5U], row[6U]);
    }
    if (tileCountsByArchetype[archetypeIdentifierIndex(ArchetypeIdentifier::BolideImpactField)][6U] != 0U ||
        tileCountsByArchetype[archetypeIdentifierIndex(ArchetypeIdentifier::MoltenSilicateOcean)][6U] != 0U ||
        tileCountsByArchetype[archetypeIdentifierIndex(ArchetypeIdentifier::GlacialCryosphereTrough)][6U] != 0U ||
        tileCountsByArchetype[archetypeIdentifierIndex(ArchetypeIdentifier::StratifiedFluvialIncision)][6U] != 0U ||
        tileCountsByArchetype[archetypeIdentifierIndex(ArchetypeIdentifier::HumusCanopyFloor)][6U] == 0U ||
        tileCountsByArchetype[archetypeIdentifierIndex(ArchetypeIdentifier::BolideImpactField)][4U] == 0U) {
        std::fprintf(stderr, "[FAIL] TerrainArchetypeMicroClutterChecks: Sandbox per-archetype invariant failed\n");
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::detail
