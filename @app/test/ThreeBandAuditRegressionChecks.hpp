#pragma once

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "stratigraphic-shell/fn/EvaluateStratigraphicShellRaymarch.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "three-band-terrain/constant/ThreeBandTerrainRenderConstants.hpp"
#include "three-band-terrain/fn/PlanVisibleBandBChunks.hpp"
#include "three-band-terrain/fn/SynthesizeTileStratigraphicShellBlock.hpp"
#include "three-band-terrain/service/BreaklineMeshletRenderer.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {

// Builds a pure un-incised planar dipping stratified relief fixture (zero impact craters, zero mesoscale incision)
// shared by P3-2/Suspicion #1/P2-5 Band B audit regression checks.
[[nodiscard]] inline engine::surfaceExplorer::SurfaceRelief buildPlanarStratifiedBandBAuditRelief(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& baseRelief,
    double planetRadiusMeters) {
    using namespace engine::surfaceExplorer;
    auto planarPlanetary = std::make_shared<PlanetarySurfaceRelief>(*baseRelief.planetaryCells);
    planarPlanetary->hasImpactCraters = false;
    planarPlanetary->impactCatalog.reset();
    planarPlanetary->impactSpatialIndex.reset();
    planarPlanetary->processFields.regionalLandscapeCache.reset();
    const std::size_t cellCount = planarPlanetary->grid->totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = planarPlanetary->grid->cellDirections[cellIndex];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double eastMeters = glm::dot(unit, explorer.east) * planetRadiusMeters;
        const double southMeters = glm::dot(unit, explorer.south) * planetRadiusMeters;
        const double planarMeters = 180.0 + 0.40 * eastMeters + 0.40 * southMeters;
        planarPlanetary->cellElevationsMeters[cellIndex] = planarMeters;
        planarPlanetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(planarMeters);
        planarPlanetary->cellSlopeMagnitudes[cellIndex] = 0.57f;
    }
    planarPlanetary->processFields.cellTopographicReliefSlope = planarPlanetary->cellSlopeMagnitudes;
    refreshPlanetarySurfaceReliefBounds(*planarPlanetary);
    SurfaceRelief planarRelief = baseRelief;
    planarRelief.planetaryCells = planarPlanetary;
    return planarRelief;
}

// Verifies P3-2 (0.0 m gap between @engine and @render Band A/B/C boundaries) and Suspicion #1 (planet-fixed
// stratigraphic elevation & joint phase across +137.4 m E, -89.2 m S re-anchoring + renderer cache invalidation).
[[nodiscard]] inline bool verifyThreeBandBoundaryAndReanchorAudit(
    render::device::GraphicsDevice& graphicsDevice, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceRelief& baseRelief,
    const engine::surfaceExplorer::SurfaceRelief& planarRelief, double planetRadiusMeters,
    engine::breaklineMeshlets::CompiledStratigraphicShellBlock& mesoscaleSampleBlockOut) {
    using namespace engine::analyticalContouring;
    using namespace engine::breaklineMeshlets;
    using namespace engine::horizonEnvelopePyramid;
    using namespace engine::surfaceExplorer;
    using namespace engine::surfaceVolumetricTerrain;
    using namespace engine::threeBandTerrain;
    using namespace render::stratigraphicShell;
    using namespace render::world;

    const double bandAGapMeters =
        std::max({std::abs(defaultBandAMaximumReachMeters - bandBMinimumDistanceMeters),
                  std::abs(volumetricTerrainCutoffRadiusMeters - bandBMinimumDistanceMeters),
                  std::abs(static_cast<double>(defaultBandAMaximumDistanceMeters) - bandBMinimumDistanceMeters)});
    const double bandBGapMeters =
        std::max({std::abs(static_cast<double>(defaultBandBNearTransitionEndMeters) - bandBNearTransitionEndMeters),
                  std::abs(static_cast<double>(defaultBandBFarTransitionStartMeters) - bandBFarTransitionStartMeters),
                  std::abs(static_cast<double>(defaultBandBMaximumDistanceMeters) - bandBMaximumHalfExtentMeters)});
    const double bandCGapMeters = std::max({std::abs(defaultHorizonInnerRadiusMeters - bandCInnerHalfExtentMeters),
                                            std::abs(defaultHorizonOuterRadiusMeters - bandCOuterHalfExtentMeters),
                                            std::abs(bandBMaximumHalfExtentMeters - bandCInnerHalfExtentMeters)});
    const bool boundaryParityOk = bandAGapMeters == 0.0 && bandBGapMeters == 0.0 && bandCGapMeters == 0.0 &&
                                  canonicalBandAMaximumDistanceMeters == 3'072.0 &&
                                  canonicalBandBMaximumDistanceMeters == 65'536.0 &&
                                  canonicalBandCOuterHalfExtentMeters == 262'144.0;

    SurfaceExplorer reanchoredExplorer = explorer;
    reanchoredExplorer.up = glm::normalize(
        surfaceDirectionToWorld(explorer, {137.4 / planetRadiusMeters, 1.0, -89.2 / planetRadiusMeters}));
    glm::dvec3 reanchoredEast{};
    glm::dvec3 reanchoredNorth{};
    engine::surfaceExplorer::detail::computeSphericalEastNorthAxes(reanchoredExplorer.up, reanchoredEast,
                                                                   reanchoredNorth);
    reanchoredExplorer.east = reanchoredEast;
    reanchoredExplorer.south = -reanchoredNorth;
    reanchoredExplorer.surfaceGridOriginCells += glm::uvec2{137U, 89U};

    const auto chartPointInExplorer = [&](const SurfaceExplorer& frame, const glm::dvec3& worldUnit) noexcept {
        const double denominator = glm::dot(worldUnit, frame.up);
        return glm::dvec2{planetRadiusMeters * glm::dot(worldUnit, frame.east) / denominator,
                          planetRadiusMeters * glm::dot(worldUnit, frame.south) / denominator};
    };
    const glm::dvec3 tileCenterWorldUnit = glm::normalize(
        surfaceDirectionToWorld(explorer, {10'240.0 / planetRadiusMeters, 1.0, -2'048.0 / planetRadiusMeters}));
    const glm::dvec3 probeWorldUnit = glm::normalize(
        surfaceDirectionToWorld(explorer, {10'287.5 / planetRadiusMeters, 1.0, -2'079.25 / planetRadiusMeters}));
    const glm::dvec2 tileCenterReanchored = chartPointInExplorer(reanchoredExplorer, tileCenterWorldUnit);
    const glm::dvec2 probeReanchored = chartPointInExplorer(reanchoredExplorer, probeWorldUnit);

    const std::array<render::world::detail::BandBSampledNodeRecord, 2U> syntheticNodes{{
        {.elevationMeters = 400.0, .bareBedrockExposure = 0.95f, .brittleDamageFraction = 0.42f},
        {.elevationMeters = 460.0, .bareBedrockExposure = 0.95f, .brittleDamageFraction = 0.42f},
    }};
    const render::world::detail::AuthoritativeBandBReliefResidual mesoscaleResidual{
        .steepWallSimplificationResidualMeters = 0.0,
        .mesoscaleDifferentialErosionMeters = 1.45,
    };
    bool originalActive = false;
    bool reanchoredActive = false;
    mesoscaleSampleBlockOut = render::world::detail::synthesizeTileStratigraphicShellBlock(
        explorer, *planarRelief.planetaryCells, planetRadiusMeters, 10'240.0, -2'048.0, 380.0, 520.0, 0.72,
        syntheticNodes, mesoscaleResidual, originalActive);
    const CompiledStratigraphicShellBlock reanchoredBlock =
        render::world::detail::synthesizeTileStratigraphicShellBlock(
            reanchoredExplorer, *planarRelief.planetaryCells, planetRadiusMeters, tileCenterReanchored.x,
            tileCenterReanchored.y, 380.0, 520.0, 0.72, syntheticNodes, mesoscaleResidual, reanchoredActive);

    const glm::vec3 probeChartOriginal{10'287.5f, 420.0f, -2'079.25f};
    const glm::vec3 probeChartReanchored{static_cast<float>(probeReanchored.x), 420.0f,
                                         static_cast<float>(probeReanchored.y)};
    const float stratigraphicElevationErrorMeters =
        std::abs(evaluateStratigraphicShellElevationMeters(mesoscaleSampleBlockOut, probeChartOriginal) -
                 evaluateStratigraphicShellElevationMeters(reanchoredBlock, probeChartReanchored));
    const glm::vec2 phaseOriginal = evaluateStratigraphicShellJointPhases(mesoscaleSampleBlockOut, probeChartOriginal);
    const glm::vec2 phaseReanchored = evaluateStratigraphicShellJointPhases(reanchoredBlock, probeChartReanchored);
    const auto wrappedPhaseDifference = [](float first, float second) noexcept {
        const float delta = std::abs(first - second);
        return std::min(delta, 1.0f - delta);
    };
    const float maximumPhaseError = std::max(wrappedPhaseDifference(phaseOriginal.x, phaseReanchored.x),
                                             wrappedPhaseDifference(phaseOriginal.y, phaseReanchored.y));

    BreaklineMeshletRenderer reanchorRenderer{};
    core::WorkQueue workQueue(2U);
    bool rendererCacheInvalidatedOnReanchor = false;
    if (reanchorRenderer.initialize(graphicsDevice)) {
        const std::vector<glm::vec4> bandBChunk{{8'192.0f, -2'048.0f, 4'096.0f, 0.0f}};
        const CoveredThreeBandStaticChunkSet emptyExcluded{};
        const auto runFrame = [&](const SurfaceExplorer& frameExplorer) -> bool {
            auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commands == nullptr) {
                return false;
            }
            const bool prepared = reanchorRenderer.prepareAndUploadFrame(
                commands, bandBChunk, {}, emptyExcluded, emptyExcluded, {0.0, 0.0}, false, frameExplorer, &baseRelief,
                planetRadiusMeters, &workQueue, false, 1U);
            if (!prepared) {
                SDL_CancelGPUCommandBuffer(commands);
                reanchorRenderer.finishSubmission(false);
                return false;
            }
            auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
            if (fence != nullptr) {
                SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
                SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            }
            reanchorRenderer.finishSubmission(fence != nullptr);
            return fence != nullptr;
        };
        const bool firstOk = runFrame(explorer) && reanchorRenderer.lastUploadedGeometryBytes() > 0U;
        const bool secondReuseOk = runFrame(explorer) && reanchorRenderer.lastUploadedGeometryBytes() == 0U;
        const bool thirdReanchorOk = runFrame(reanchoredExplorer) &&
                                     reanchorRenderer.lastUploadedGeometryBytes() > 0U &&
                                     reanchorRenderer.hasDrawableMeshlets();
        const ThreeBandFrameIdentity originalIdentity =
            makeThreeBandFrameIdentity(explorer, baseRelief, planetRadiusMeters, 1U);
        const ThreeBandFrameIdentity reanchoredIdentity =
            makeThreeBandFrameIdentity(reanchoredExplorer, baseRelief, planetRadiusMeters, 1U);
        rendererCacheInvalidatedOnReanchor =
            firstOk && secondReuseOk && thirdReanchorOk && (originalIdentity != reanchoredIdentity);
    }

    const bool passed = boundaryParityOk && originalActive && reanchoredActive &&
                        stratigraphicElevationErrorMeters < 0.05f && maximumPhaseError < 1.0e-4f &&
                        rendererCacheInvalidatedOnReanchor;
    std::printf("[three-band-audit] P3-2/S1 | gaps=(%.1f,%.1f,%.1f)m reanchorElevErr=%.4fm phaseErr=%.2e "
                "cacheInv=%d pass=%d\n",
                bandAGapMeters, bandBGapMeters, bandCGapMeters, stratigraphicElevationErrorMeters, maximumPhaseError,
                rendererCacheInvalidatedOnReanchor ? 1 : 0, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
