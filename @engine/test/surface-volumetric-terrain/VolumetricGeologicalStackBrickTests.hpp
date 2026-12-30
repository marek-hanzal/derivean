#pragma once

#include "surface-explorer/fn/EvaluateVolumetricMultiSpanClearance.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-player-collision/fn/BuildVolumetricTerrainCollisionShape.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricGeologicalStack.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <Jolt/Core/Factory.h>
#include <Jolt/Jolt.h>
#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/RegisterTypes.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test::volumetricGeologicalStackTests {

struct VolumeStackBrickAuditMetrics {
    std::size_t totalVertices = 0U;
    std::size_t totalTriangles = 0U;
    std::size_t overhangTriangleCount = 0U;
    float minimumNormalY = 1.0f;
    float minimumStratigraphicOffsetMeters = 1.0e9f;
    float maximumStratigraphicOffsetMeters = -1.0e9f;
    bool allNormalsFiniteUnit = true;
    bool validJoltShapeBuilt = false;
    double averageMillisecondsPerBrick = 0.0;
};

[[nodiscard]] inline VolumeStackBrickAuditMetrics buildAndAuditVolumeStackBricks(
    const terrainArchetypes::GeologicalStackRecipe& recipe, double baseElevationMeters, double eastSlopeGradient,
    std::uint32_t brickEdgeMeters, core::WorkQueue& fourThreadQueue, bool& parallelDeterminismPassedOut) {
    using namespace surfaceVolumetricTerrain;
    using namespace volumetricFixtures;

    const auto explorer = makeMidLatitudeVolumetricExplorer();
    const auto cliffPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                          .baseElevationMeters = baseElevationMeters,
                                                                          .eastSlopeGradient = eastSlopeGradient,
                                                                          .coarseSiliciclasticMeters = 6.0f,
                                                                          .fineSiliciclasticMeters = 8.0f,
                                                                          .carbonateMeters = 5.0f,
                                                                          .lithificationFraction = 0.90f,
                                                                          .brittleDamage = 0.60f,
                                                                          .soilThicknessMeters = 0.35f,
                                                                          .vegetationBiomass = 1.2f,
                                                                          .principalStrikeEast = 0.0f,
                                                                          .principalStrikeNorth = 1.0f,
                                                                      });

    VolumetricTerrainColumnGrid columnGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *cliffPlanet, testEarthRadiusMeters, 0, 0, brickEdgeMeters);
    // Activate the tested VolumeStack recipe across all 19x19 columns and hoist 19x19 PreparedGeologicalColumnStacks.
    for (VolumetricTerrainColumnContext& corner : columnGrid.cornerColumns) {
        corner.archetypeWorldContext.elevationMeters = baseElevationMeters + 6.0;
        corner.archetypeWorldContext.hasGeologicalStackRecipeOverride = true;
        corner.archetypeWorldContext.geologicalStackRecipeOverride = &recipe;
        corner.archetypeWorldContext.lithosphereFabricStrength = 0.85;
        corner.hasGeologicalStackRecipe = true;
        corner.geologicalStackRecipeWeight = 1.0f;
        corner.geologicalStackRecipe = recipe;
        corner.geologicalColumnMacroCoupling = {};
    }
    prepareVolumetricColumnGridGeologicalStacks(columnGrid, nullptr);
    columnGrid.minimumEnvelopeElevationMeters = std::numeric_limits<double>::infinity();
    columnGrid.maximumEnvelopeElevationMeters = -std::numeric_limits<double>::infinity();
    detail::updateVolumetricColumnGridActiveEnvelope(columnGrid);

    const std::vector<VolumetricTerrainBrickKey> activeKeys = planVolumetricTerrainBricksFromColumnGrid(columnGrid);
    VolumeStackBrickAuditMetrics metrics{};
    parallelDeterminismPassedOut = !activeKeys.empty();

    std::vector<VolumetricTerrainBrickMesh> singleThreadMeshes(activeKeys.size());
    std::vector<VolumetricTerrainBrickMesh> fourThreadMeshes(activeKeys.size());

    const auto startTime = std::chrono::steady_clock::now();
    for (std::size_t keyIndex = 0U; keyIndex < activeKeys.size(); ++keyIndex) {
        singleThreadMeshes[keyIndex] = buildVolumetricTerrainBrickMesh(columnGrid, activeKeys[keyIndex], false);
    }
    const auto endTime = std::chrono::steady_clock::now();
    if (!activeKeys.empty()) {
        metrics.averageMillisecondsPerBrick = std::chrono::duration<double, std::milli>(endTime - startTime).count() /
                                              static_cast<double>(activeKeys.size());
    }

    fourThreadQueue.runBatch(activeKeys.size(), [&](std::size_t keyIndex) {
        fourThreadMeshes[keyIndex] = buildVolumetricTerrainBrickMesh(columnGrid, activeKeys[keyIndex], false);
    });

    if (JPH::Factory::sInstance == nullptr) {
        JPH::RegisterDefaultAllocator();
        JPH::Factory::sInstance = new JPH::Factory();
        JPH::RegisterTypes();
    }

    for (std::size_t keyIndex = 0U; keyIndex < activeKeys.size(); ++keyIndex) {
        const VolumetricTerrainBrickMesh& renderMesh = singleThreadMeshes[keyIndex];
        const VolumetricTerrainBrickMesh& parallelMesh = fourThreadMeshes[keyIndex];
        if (renderMesh.vertices.size() != parallelMesh.vertices.size() ||
            renderMesh.triangleIndices != parallelMesh.triangleIndices ||
            (!renderMesh.vertices.empty() &&
             std::memcmp(renderMesh.vertices.data(), parallelMesh.vertices.data(),
                         renderMesh.vertices.size() * sizeof(VolumetricTerrainVertex)) != 0)) {
            parallelDeterminismPassedOut = false;
        }
        if (renderMesh.empty || renderMesh.vertices.empty() || renderMesh.triangleIndices.size() < 3U) {
            continue;
        }

        metrics.totalVertices += renderMesh.vertices.size();
        const std::size_t surfaceIndexCount =
            renderMesh.surfaceTriangleIndexCount > 0U
                ? std::min<std::size_t>(renderMesh.surfaceTriangleIndexCount, renderMesh.triangleIndices.size())
                : renderMesh.triangleIndices.size();
        metrics.totalTriangles += surfaceIndexCount / 3U;

        for (const VolumetricTerrainVertex& vertex : renderMesh.vertices) {
            const float normalLength = glm::length(vertex.unitNormal);
            if (!std::isfinite(normalLength) || std::abs(normalLength - 1.0f) > 5.0e-3f ||
                !std::isfinite(vertex.stratigraphicHeightOffsetMeters) || !std::isfinite(vertex.fractureProximity) ||
                !std::isfinite(vertex.layerHardness) || !std::isfinite(vertex.mantleCoverWeight)) {
                metrics.allNormalsFiniteUnit = false;
            }
            metrics.minimumStratigraphicOffsetMeters =
                std::min(metrics.minimumStratigraphicOffsetMeters, vertex.stratigraphicHeightOffsetMeters);
            metrics.maximumStratigraphicOffsetMeters =
                std::max(metrics.maximumStratigraphicOffsetMeters, vertex.stratigraphicHeightOffsetMeters);
        }

        for (std::size_t offset = 0U; offset + 2U < surfaceIndexCount; offset += 3U) {
            const float averageNormalY = (renderMesh.vertices[renderMesh.triangleIndices[offset]].unitNormal.y +
                                          renderMesh.vertices[renderMesh.triangleIndices[offset + 1U]].unitNormal.y +
                                          renderMesh.vertices[renderMesh.triangleIndices[offset + 2U]].unitNormal.y) /
                                         3.0f;
            metrics.minimumNormalY = std::min(metrics.minimumNormalY, averageNormalY);
            if (averageNormalY < -0.15f) {
                ++metrics.overhangTriangleCount;
            }
        }

        // Verify 1:1 Jolt MeshShape extraction from geometryOnlyForCollision mesh on the exact same brick.
        const VolumetricTerrainBrickMesh collisionMesh =
            buildVolumetricTerrainBrickMesh(columnGrid, activeKeys[keyIndex], true);
        if (!collisionMesh.empty && collisionMesh.surfaceVertexCount == renderMesh.surfaceVertexCount) {
            const JPH::RefConst<JPH::Shape> joltShape =
                surfaceExplorer::detail::buildSingleVolumetricBrickCollisionShape(collisionMesh);
            if (joltShape != nullptr) {
                metrics.validJoltShapeBuilt = true;
            }
        }
    }
    return metrics;
}

[[nodiscard]] inline bool checkVolumeStackBandADualContouringAndJolt() {
    core::WorkQueue fourThreadQueue(4U);

    bool escarpmentDeterministic = false;
    const VolumeStackBrickAuditMetrics escarpmentMetrics = buildAndAuditVolumeStackBricks(
        terrainArchetypes::stratifiedEscarpmentRecipe, 112.0, 1.05, 16U, fourThreadQueue, escarpmentDeterministic);

    bool foldedDeterministic = false;
    const VolumeStackBrickAuditMetrics foldedMetrics = buildAndAuditVolumeStackBricks(
        terrainArchetypes::foldedThrustBedrockRecipe, 112.0, 1.05, 16U, fourThreadQueue, foldedDeterministic);

    bool pillarDeterministic = false;
    const VolumeStackBrickAuditMetrics pillarMetrics = buildAndAuditVolumeStackBricks(
        terrainArchetypes::jointedBlockyBedrockRecipe, 112.0, 1.05, 16U, fourThreadQueue, pillarDeterministic);

    const float foldedStrataSpanMeters =
        foldedMetrics.maximumStratigraphicOffsetMeters - foldedMetrics.minimumStratigraphicOffsetMeters;
    const bool escarpmentPassed = escarpmentDeterministic && escarpmentMetrics.totalTriangles >= 100U &&
                                  escarpmentMetrics.overhangTriangleCount >= 4U &&
                                  escarpmentMetrics.minimumNormalY < -0.20f && escarpmentMetrics.allNormalsFiniteUnit &&
                                  escarpmentMetrics.validJoltShapeBuilt &&
                                  escarpmentMetrics.averageMillisecondsPerBrick <= 3.5;
    const bool pillarPassed = pillarDeterministic && pillarMetrics.totalTriangles >= 100U &&
                              pillarMetrics.overhangTriangleCount >= 4U && pillarMetrics.minimumNormalY < -0.20f &&
                              pillarMetrics.allNormalsFiniteUnit && pillarMetrics.validJoltShapeBuilt &&
                              pillarMetrics.averageMillisecondsPerBrick <= 3.5;
    const bool foldedPassed = foldedDeterministic && foldedMetrics.totalTriangles >= 100U &&
                              foldedMetrics.allNormalsFiniteUnit && foldedMetrics.validJoltShapeBuilt &&
                              foldedStrataSpanMeters > 8.0f && foldedMetrics.averageMillisecondsPerBrick <= 3.5;

    std::printf("[volumetric-terrain] VolumeStack escarpment tris=%zu overhangTris=%zu minNormalY=%.3f jolt=%d "
                "avg=%.3f ms/brick | pillars tris=%zu overhangTris=%zu minNormalY=%.3f jolt=%d avg=%.3f ms/brick | "
                "folded tris=%zu strataSpan=%.2f m jolt=%d avg=%.3f ms/brick\n",
                escarpmentMetrics.totalTriangles, escarpmentMetrics.overhangTriangleCount,
                escarpmentMetrics.minimumNormalY, escarpmentMetrics.validJoltShapeBuilt ? 1 : 0,
                escarpmentMetrics.averageMillisecondsPerBrick, pillarMetrics.totalTriangles,
                pillarMetrics.overhangTriangleCount, pillarMetrics.minimumNormalY,
                pillarMetrics.validJoltShapeBuilt ? 1 : 0, pillarMetrics.averageMillisecondsPerBrick,
                foldedMetrics.totalTriangles, foldedStrataSpanMeters, foldedMetrics.validJoltShapeBuilt ? 1 : 0,
                foldedMetrics.averageMillisecondsPerBrick);

    if (!escarpmentPassed || !pillarPassed || !foldedPassed) {
        std::fprintf(stderr, "[FAIL] VolumetricGeologicalStackBrickTests failed (escarpment=%d pillars=%d folded=%d)\n",
                     escarpmentPassed ? 1 : 0, pillarPassed ? 1 : 0, foldedPassed ? 1 : 0);
        return false;
    }

    // P0.6 regression: verify VolumeStack multi-span overhang air clearance and surface footing agree with the
    // 3D VolumeStack SDF even when zero legacy StratifiedContinuum tiles exist.
    const auto explorer = volumetricFixtures::makeMidLatitudeVolumetricExplorer();
    const auto escarpmentPlanet = volumetricFixtures::buildSyntheticVolumetricPlanet(
        explorer, volumetricFixtures::SyntheticVolumetricPlanetConfiguration{
                      .baseElevationMeters = 440.0,
                      .eastSlopeGradient = 1.65,
                      .coarseSiliciclasticMeters = 200.0f,
                      .fineSiliciclasticMeters = 140.0f,
                      .carbonateMeters = 60.0f,
                      .lithificationFraction = 0.92f,
                      .brittleDamage = 0.55f,
                      .soilThicknessMeters = 0.15f,
                      .vegetationBiomass = 0.05f,
                      .budykoAridityIndex = 6.5f,
                      .runoffDischargeCubicMetersPerSecond = 0.8f,
                      .principalStrikeEast = 0.0f,
                      .principalStrikeNorth = 1.0f,
                      .hasActiveMultiscaleLandforms = true,
                  });
    surfaceExplorer::SurfaceRelief escarpmentRelief{};
    escarpmentRelief.planetaryCells = escarpmentPlanet;
    bool detectedMultiSpanOverhangCeiling = false;
    bool detectedVolumeStackSupportOffset = false;
    std::uint32_t triangleHint = surfaceExplorer::invalidDelaunayTriangleHint;
    for (int sampleSouth = -16; sampleSouth <= 16 && !detectedMultiSpanOverhangCeiling; sampleSouth += 4) {
        for (int sampleEast = -16; sampleEast <= 16 && !detectedMultiSpanOverhangCeiling; sampleEast += 2) {
            const glm::dvec2 chartPosition{static_cast<double>(sampleEast), static_cast<double>(sampleSouth)};
            const double approximateBedElevation = 440.0 + 1.65 * chartPosition.x;
            const auto supportElevation = surfaceExplorer::detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
                explorer, escarpmentRelief, volumetricFixtures::testEarthRadiusMeters, chartPosition, triangleHint);
            if (!supportElevation.has_value() || !std::isfinite(*supportElevation)) {
                continue;
            }
            if (std::abs(*supportElevation - approximateBedElevation) > 0.02) {
                detectedVolumeStackSupportOffset = true;
            }
            for (double verticalOffset = -8.0; verticalOffset <= -0.5; verticalOffset += 1.0) {
                const auto clearance = surfaceExplorer::detail::evaluateVolumetricColumnAirClearanceAtElevation(
                    explorer, escarpmentRelief, volumetricFixtures::testEarthRadiusMeters, chartPosition,
                    *supportElevation + verticalOffset, 0.4, triangleHint);
                if (clearance.has_value() && clearance->hasLocalCeiling && clearance->isBelowHighestRoof) {
                    detectedMultiSpanOverhangCeiling = true;
                    break;
                }
            }
        }
    }
    if (!detectedMultiSpanOverhangCeiling || !detectedVolumeStackSupportOffset) {
        const auto diagColumn = surfaceExplorer::detail::sampleVolumetricColumnWithSlopeGradient(
            explorer, *escarpmentPlanet, volumetricFixtures::testEarthRadiusMeters, {0.0, 0.0}, triangleHint,
            &escarpmentRelief);
        std::fprintf(stderr,
                     "[FAIL] VolumetricGeologicalStackBrickTests P0.6 clearance/support failed (ceiling=%d support=%d "
                     "primary=%u hasStack=%d weight=%.2f slope=%.2f softRecess=%.2f)\n",
                     detectedMultiSpanOverhangCeiling ? 1 : 0, detectedVolumeStackSupportOffset ? 1 : 0,
                     static_cast<unsigned>(diagColumn.primaryArchetype), diagColumn.hasGeologicalStackRecipe ? 1 : 0,
                     diagColumn.geologicalStackRecipeWeight, diagColumn.macroSlopeMagnitude,
                     diagColumn.geologicalStackRecipe.softLayerRecessDepthMeters);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::volumetricGeologicalStackTests
