#pragma once

#include "StratigraphicShellGpuDispatchHelper.hpp"
#include "ThreeBandAuditRegressionChecks.hpp"

#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/fn/BuildBandBMeshletTile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {

// Verifies P2-5 (un-incised planar slope with high competenceRange produces exact 0.0 m invented geometric recession
// while preserving dipping bed optics & cleavage normal shading; incised/simplified cliffs bound recession strictly
// within authoritative relief and match CPU <-> Metal GPU to < 1e-6).
[[nodiscard]] inline bool verifyThreeBandAuditRegressions(render::device::GraphicsDevice& graphicsDevice,
                                                          const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                          const engine::surfaceExplorer::SurfaceRelief& baseRelief,
                                                          double planetRadiusMeters) {
    using namespace engine::breaklineMeshlets;
    using namespace engine::surfaceExplorer;
    using namespace render::stratigraphicShell;
    using namespace render::world;

    const SurfaceRelief planarRelief = buildPlanarStratifiedBandBAuditRelief(explorer, baseRelief, planetRadiusMeters);
    CompiledStratigraphicShellBlock mesoscaleBlock{};
    const bool boundaryAndReanchorOk = verifyThreeBandBoundaryAndReanchorAudit(
        graphicsDevice, explorer, baseRelief, planarRelief, planetRadiusMeters, mesoscaleBlock);

    const BandBMeshletTileKey tileKey{{8'192, -2'048, 4'096}, 0U};
    const CompiledBandBMeshletTile planarTile =
        buildBandBMeshletTile(tileKey, explorer, planarRelief, planetRadiusMeters);
    // Authoritatively incised escarpment: add a real gently curved crater wall on the 0.72 bare-bedrock cliff so QEM
    // genuinely simplifies sub-tile relief (< maximumQuadricErrorSquareMeters) and bounds shell depth by that residual.
    auto incisedPlanetary = std::make_shared<PlanetarySurfaceRelief>(*planarRelief.planetaryCells);
    const glm::dvec3 incisedCraterDirection =
        glm::normalize(surfaceDirectionToWorld(explorer, {10'240.0 / planetRadiusMeters, 1.0, 0.0}));
    std::uint32_t incisedHostCellIndex = 0U;
    double bestHostDot = -2.0;
    for (std::size_t cellIndex = 0U; cellIndex < incisedPlanetary->grid->totalCellCount; ++cellIndex) {
        const auto& cellDirection = incisedPlanetary->grid->cellDirections[cellIndex];
        const double alignment =
            glm::dot(glm::dvec3{cellDirection.coordinateX, cellDirection.coordinateY, cellDirection.coordinateZ},
                     incisedCraterDirection);
        if (alignment > bestHostDot) {
            bestHostDot = alignment;
            incisedHostCellIndex = static_cast<std::uint32_t>(cellIndex);
        }
    }
    auto incisedCatalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    static_cast<void>(incisedCatalog->macroCraters.append(simulation::crustalImpacts::ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(incisedCraterDirection.x),
        .centerDirectionY = static_cast<float>(incisedCraterDirection.y),
        .centerDirectionZ = static_cast<float>(incisedCraterDirection.z),
        .rimRadiusMeters = 3'000.0f,
        .excavationDepthMeters = 120.0f,
        .rimHeightMeters = 30.0f,
        .hostCellIndex = incisedHostCellIndex,
        .morphologySeed = 587U,
    }));
    incisedPlanetary->impactCatalog = incisedCatalog;
    incisedPlanetary->impactSpatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*incisedPlanetary->grid, planetRadiusMeters,
                                                                  *incisedCatalog));
    incisedPlanetary->hasImpactCraters = true;
    SurfaceRelief incisedRelief = planarRelief;
    incisedRelief.planetaryCells = incisedPlanetary;
    const CompiledBandBMeshletTile incisedCraterTile =
        buildBandBMeshletTile(tileKey, explorer, incisedRelief, planetRadiusMeters);

    bool allPlanarHorizonsZeroRecession =
        planarTile.hasActiveShellBlock && planarTile.stratigraphicShellBlock.horizonCount >= 2U;
    for (std::uint32_t horizonIndex = 0U; horizonIndex < planarTile.stratigraphicShellBlock.horizonCount;
         ++horizonIndex) {
        if (planarTile.stratigraphicShellBlock.horizons[horizonIndex].elevationRecessionAndCementation.z != 0.0f) {
            allPlanarHorizonsZeroRecession = false;
        }
    }
    const bool planarZeroInventedDepth =
        allPlanarHorizonsZeroRecession && planarTile.stratigraphicShellBlock.shellDepthAndTransitionMeters.x == 0.0f &&
        planarTile.stratigraphicShellBlock.cleavageFrame.cleavageModulationParameters.y == 0.0f;
    const bool incisedBoundedOk = incisedCraterTile.hasActiveShellBlock &&
                                  incisedCraterTile.stratigraphicShellBlock.shellDepthAndTransitionMeters.x > 0.0f &&
                                  incisedCraterTile.stratigraphicShellBlock.shellDepthAndTransitionMeters.x <= 3.5f &&
                                  mesoscaleBlock.horizonCount >= 2U &&
                                  mesoscaleBlock.shellDepthAndTransitionMeters.x > 0.0f &&
                                  mesoscaleBlock.shellDepthAndTransitionMeters.x <= 1.45f + 1.0e-5f;

    const std::array<CompiledStratigraphicShellBlock, 3U> gpuBlocks{
        planarTile.stratigraphicShellBlock,
        mesoscaleBlock,
        incisedCraterTile.stratigraphicShellBlock,
    };
    const auto makeAuditQuery = [](std::uint32_t blockIndex, const CompiledStratigraphicShellBlock& block) noexcept {
        const float midElevation =
            0.5f * (block.farTransitionAndElevationBoundsMeters.y + block.farTransitionAndElevationBoundsMeters.z);
        return StratigraphicShellRaymarchGpuQuery{
            .entryPositionAndDistanceMeters = {10'240.0f, midElevation, -2'048.0f, 8'000.0f},
            .macroWallUnitNormalAndReserved = {1.0f, 0.0f, 0.0f, 0.0f},
            .viewRayDirectionUnitAndReserved = {-1.0f, 0.0f, 0.0f, 0.0f},
            .lightDirectionUnitAndReserved = {glm::normalize(glm::vec3{1.0f, 1.0f, 0.0f}), 0.0f},
            .shellBlockIndex = blockIndex,
            .linearStepCount = 8U,
            .binaryRefinementStepCount = 6U,
            .shadowStepCount = 6U,
        };
    };
    const std::array<StratigraphicShellRaymarchGpuQuery, 3U> gpuQueries{
        makeAuditQuery(0U, gpuBlocks[0U]),
        makeAuditQuery(1U, gpuBlocks[1U]),
        makeAuditQuery(2U, gpuBlocks[2U]),
    };

    std::vector<StratigraphicShellRaymarchResult> gpuResults;
    float maximumGpuParityDifference = 1.0f;
    bool gpuShellChecksOk = false;
    if (dispatchStratigraphicShellRaymarchGpu(graphicsDevice, gpuBlocks, gpuQueries, gpuResults) &&
        gpuResults.size() == gpuQueries.size()) {
        maximumGpuParityDifference = 0.0f;
        bool discreteMatch = true;
        for (std::size_t queryIndex = 0U; queryIndex < gpuQueries.size(); ++queryIndex) {
            const auto& query = gpuQueries[queryIndex];
            const StratigraphicShellRaymarchResult cpuResult = evaluateStratigraphicShellRaymarchReference(
                gpuBlocks[query.shellBlockIndex],
                StratigraphicShellRaymarchInput{
                    .entryPositionMeters = glm::vec3{query.entryPositionAndDistanceMeters},
                    .macroWallUnitNormal = glm::vec3{query.macroWallUnitNormalAndReserved},
                    .viewRayDirectionUnit = glm::vec3{query.viewRayDirectionUnitAndReserved},
                    .lightDirectionUnit = glm::vec3{query.lightDirectionUnitAndReserved},
                    .distanceFromObserverMeters = query.entryPositionAndDistanceMeters.w,
                    .linearStepCount = query.linearStepCount,
                    .binaryRefinementStepCount = query.binaryRefinementStepCount,
                    .shadowStepCount = query.shadowStepCount,
                });
            const auto componentDelta = [](glm::vec4 first, glm::vec4 second) noexcept {
                const glm::vec4 delta = glm::abs(first - second);
                return std::max({delta.x, delta.y, delta.z, delta.w});
            };
            maximumGpuParityDifference =
                std::max({maximumGpuParityDifference,
                          componentDelta(gpuResults[queryIndex].hitPositionAndDisplacedDepthMeters,
                                         cpuResult.hitPositionAndDisplacedDepthMeters),
                          componentDelta(gpuResults[queryIndex].surfaceNormalAndShadowVisibility,
                                         cpuResult.surfaceNormalAndShadowVisibility),
                          componentDelta(gpuResults[queryIndex].effectiveAlbedoAndRoughness,
                                         cpuResult.effectiveAlbedoAndRoughness),
                          std::abs(gpuResults[queryIndex].cementationFraction - cpuResult.cementationFraction),
                          std::abs(gpuResults[queryIndex].shellFadeWeight - cpuResult.shellFadeWeight)});
            if (gpuResults[queryIndex].hitHorizonIndex != cpuResult.hitHorizonIndex ||
                gpuResults[queryIndex].hitValid != cpuResult.hitValid) {
                discreteMatch = false;
            }
        }
        const bool planarGpuZeroDepthAndShadingNormal =
            gpuResults[0U].hitValid == 1U && gpuResults[0U].hitPositionAndDisplacedDepthMeters.w == 0.0f &&
            gpuResults[0U].surfaceNormalAndShadowVisibility.w == 1.0f &&
            glm::length(glm::vec3{gpuResults[0U].surfaceNormalAndShadowVisibility} - glm::vec3{1.0f, 0.0f, 0.0f}) >
                1.0e-3f;
        const bool incisedGpuBounded =
            gpuResults[1U].hitValid == 1U &&
            gpuResults[1U].hitPositionAndDisplacedDepthMeters.w <=
                mesoscaleBlock.shellDepthAndTransitionMeters.x + 1.0e-4f &&
            gpuResults[2U].hitValid == 1U &&
            gpuResults[2U].hitPositionAndDisplacedDepthMeters.w <=
                incisedCraterTile.stratigraphicShellBlock.shellDepthAndTransitionMeters.x + 1.0e-4f;
        gpuShellChecksOk = discreteMatch && maximumGpuParityDifference < 1.0e-6f &&
                           planarGpuZeroDepthAndShadingNormal && incisedGpuBounded;
    }

    const bool passed = boundaryAndReanchorOk && planarZeroInventedDepth && incisedBoundedOk && gpuShellChecksOk;
    std::printf("[three-band-audit] P2-5 | planarDepth=%.3fm mesoscaleDepth=%.3fm craterDepth=%.3fm "
                "crater=(active=%d,horizons=%u,verts=%zu,tris=%u) cpuGpuMaxDiff=%.2e pass=%d\n",
                planarTile.stratigraphicShellBlock.shellDepthAndTransitionMeters.x,
                mesoscaleBlock.shellDepthAndTransitionMeters.x,
                incisedCraterTile.stratigraphicShellBlock.shellDepthAndTransitionMeters.x,
                incisedCraterTile.hasActiveShellBlock ? 1 : 0, incisedCraterTile.stratigraphicShellBlock.horizonCount,
                incisedCraterTile.vertices.size(), incisedCraterTile.triangleIndexCount / 3U,
                maximumGpuParityDifference, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
