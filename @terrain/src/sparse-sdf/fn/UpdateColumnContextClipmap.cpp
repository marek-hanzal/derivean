// Cohesive 9-ring toroidal ColumnContextClipmap orchestrator (340 lines): coordinates chart re-anchor reprojection,
// ground-clearance-aware ring activation, progressive/full ring dirty scheduling, live-flow patching, and GPU spans.
#include "sparse-sdf/fn/UpdateColumnContextClipmap.hpp"

#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "predictive-streaming/fn/PredictStreamingFocus.hpp"
#include "predictive-streaming/fn/ResolveSurfaceExplorerStreamingMotion.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/fn/EmitDirtyClipmapSpans.hpp"
#include "sparse-sdf/fn/EvaluateClipmapRingDirtyCells.hpp"
#include "sparse-sdf/fn/InternColumnContextTables.hpp"
#include "sparse-sdf/fn/PackSparseSdfGpuSchemas.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/fn/ReprojectPreservedClipmapRings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <utility>

namespace derivean::terrain::sparseSdf {
namespace {

// Ground-clearance-aware activation thresholds with hysteresis so Rings 0 & 1 stay smoothly ready below 400 m
// terrain clearance (and alongside steep cliffs) rather than snapping abruptly at fixed sea-level/valley altitudes.
constexpr double groundClearanceActivateRingZeroMeters = 400.0;
constexpr double groundClearanceFreezeRingZeroMeters = 560.0;
constexpr double groundClearanceActivateRingOneMeters = 1200.0;
constexpr double groundClearanceFreezeRingOneMeters = 1600.0;
constexpr float nearbyTerrainClearanceProbeHalfExtentMeters = 256.0f;

} // namespace

void resetColumnContextClipmap(ColumnContextClipmapState& clipmapState) {
    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        clipmapState.rings[ringIndex] = ToroidalClipmapRingState{
            .gridSide = sparseSdfClipmapRingSide,
            .bufferBaseCellOffset = ringIndex * sparseSdfClipmapCellsPerRing,
            .cellSpacingMeters = sparseSdfClipmapRingCellSpacingsMeters[ringIndex],
            .originCellX = 0,
            .originCellZ = 0,
            .preservedOriginEastMeters = 0.0f,
            .preservedOriginSouthMeters = 0.0f,
            .hasPreservedOriginChartMeters = false,
            .initialized = false,
        };
    }
    clipmapState.ringTranslucentFluidCellCounts.fill(0U);
    clipmapState.ringOpaqueFluidCellCounts.fill(0U);
    clipmapState.ringHighEmissionCellCounts.fill(0U);
    clipmapState.cpuCells.resize(sparseSdfClipmapTotalCellCount);
    clipmapState.mortonEnvelopeTiles.assign(sparseSdfClipmapTotalEnvelopeTileCount,
                                            makeDefaultColumnContextSpatialEnvelopeTile());
    clipmapState.baselineFluidCells.assign(sparseSdfLocalFlowBaselineCellCount, BaselineColumnFluidState{});
    clipmapState.gpuRecipes.clear();
    clipmapState.recipeInternTable.fill(OpenAddressedInternSlot{});
    clipmapState.gpuStratigraphyRecords.clear();
    clipmapState.stratigraphyInternTable.fill(OpenAddressedInternSlot{});
    clipmapState.cachedVoronoiStratigraphyHot.clear();
    clipmapState.cachedVoronoiStratigraphyCold.clear();
    clipmapState.cachedColumnInternedStratigraphyIndex.clear();
    clipmapState.cachedStratigraphyPlanetSeed = 0U;
    clipmapState.cachedStratigraphyBaseRevision = 0U;
    clipmapState.cachedStratigraphyStatePointer = nullptr;
    clipmapState.cachedStratigraphyPlanetaryCellsPointer = nullptr;

    const GpuGeologicalStackRecipe defaultGpuRecipe =
        packGpuGeologicalStackRecipe(engine::terrainArchetypes::GeologicalStackRecipe{});
    clipmapState.gpuRecipes.push_back(defaultGpuRecipe);
    detail::seedDefaultInternHashSlot(clipmapState.recipeInternTable, defaultGpuRecipe);
    const GpuColumnStratigraphyRecord defaultGpuStratigraphy =
        packGpuColumnStratigraphyRecord(engine::terrainArchetypes::SharedColumnHorizonProfile{});
    clipmapState.gpuStratigraphyRecords.push_back(defaultGpuStratigraphy);
    detail::seedDefaultInternHashSlot(clipmapState.stratigraphyInternTable, defaultGpuStratigraphy);
    clipmapState.activeTableEpoch = 0U;
    clipmapState.recipeEpochWriteCursor = 1U;
    clipmapState.stratigraphyEpochWriteCursor = 1U;
    clipmapState.internTableOverflowCount = 0U;
    clipmapState.loggedInternTableOverflow = false;

    clipmapState.previousLocalFlowBounds = {};
    clipmapState.pendingFullRebuildRingMask = 0U;
    clipmapState.minimumValidRingIndex = 0U;
    clipmapState.maximumValidRingCount = sparseSdfClipmapRingCount;
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
    clipmapState.lastScrolledRingMask = 0U;
    clipmapState.lastMutatedSolidRingMask = 0U;
    clipmapState.lastDirtyFluidRingMask = 0U;
    clipmapState.hasAnyTranslucentFluidCells = false;
    clipmapState.hasAnyOpaqueFluidCells = false;
    clipmapState.hasAnyHighEmissionCells = false;
    clipmapState.initialized = true;
}

void updateColumnContextClipmapForObserver(ColumnContextClipmapState& clipmapState,
                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                           double planetRadiusMeters, core::WorkQueue* workQueue, bool forceFullRefresh,
                                           std::vector<DirtyClipmapBufferSpan>& dirtySpansOut, bool& tablesChangedOut,
                                           bool localFlowPatchChanged, bool allowProgressiveStreaming,
                                           bool isSamePlanetChartReanchor,
                                           const PreviousChartFrameBasis& previousChartBasis) {
    dirtySpansOut.clear();
    tablesChangedOut = false;
    clipmapState.lastDirtyCellCount = 0U;
    clipmapState.lastDirtyRingMask = 0U;
    clipmapState.lastScrolledRingMask = 0U;
    clipmapState.lastMutatedSolidRingMask = 0U;
    clipmapState.lastDirtyFluidRingMask = 0U;

    const bool hasValidPlanetary =
        relief.planetaryCells && engine::surfaceExplorer::hasValidPlanetarySurfaceRelief(*relief.planetaryCells);
    const auto* stratigraphyState = (hasValidPlanetary && relief.planetaryCells->processFields.sourceColumns)
                                        ? &relief.planetaryCells->processFields.sourceColumns->stratigraphy
                                        : nullptr;

    std::uint32_t minimumActiveRing = 0U;
    if (allowProgressiveStreaming) {
        const double groundElevationMeters =
            engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(explorer, planetRadiusMeters, &relief);
        const double feetElevationMeters =
            engine::surfaceExplorer::readSurfaceExplorerFeetElevationMeters(explorer, planetRadiusMeters, &relief);
        const double rawClearanceMeters = (std::isfinite(feetElevationMeters) && std::isfinite(groundElevationMeters))
                                              ? (feetElevationMeters - groundElevationMeters)
                                              : explorer.altitudeMeters;
        double effectiveTerrainClearanceMeters = std::max(0.0, rawClearanceMeters);
        if (clipmapState.initialized && !forceFullRefresh && std::isfinite(feetElevationMeters)) {
            float nearbyMinimumElevationMeters = 0.0f;
            float nearbyMaximumElevationMeters = 0.0f;
            float unusedUpwardMarginMeters = 0.0f;
            float unusedDownwardMarginMeters = 0.0f;
            const float observerEastMeters = static_cast<float>(explorer.chartMeters.x);
            const float observerSouthMeters = static_cast<float>(explorer.chartMeters.y);
            queryColumnContextElevationEnvelopeMeters(
                clipmapState, observerEastMeters - nearbyTerrainClearanceProbeHalfExtentMeters,
                observerEastMeters + nearbyTerrainClearanceProbeHalfExtentMeters,
                observerSouthMeters - nearbyTerrainClearanceProbeHalfExtentMeters,
                observerSouthMeters + nearbyTerrainClearanceProbeHalfExtentMeters, nearbyMinimumElevationMeters,
                nearbyMaximumElevationMeters, unusedUpwardMarginMeters, unusedDownwardMarginMeters);
            if (std::isfinite(nearbyMaximumElevationMeters)) {
                const double nearbyWallClearanceMeters =
                    std::max(0.0, feetElevationMeters - static_cast<double>(nearbyMaximumElevationMeters));
                effectiveTerrainClearanceMeters = std::min(effectiveTerrainClearanceMeters, nearbyWallClearanceMeters);
            }
        }
        const double ringZeroThresholdMeters = clipmapState.rings[0U].initialized
                                                   ? groundClearanceFreezeRingZeroMeters
                                                   : groundClearanceActivateRingZeroMeters;
        const double ringOneThresholdMeters = clipmapState.rings[1U].initialized ? groundClearanceFreezeRingOneMeters
                                                                                 : groundClearanceActivateRingOneMeters;
        if (effectiveTerrainClearanceMeters > ringOneThresholdMeters) {
            minimumActiveRing = 2U;
        } else if (effectiveTerrainClearanceMeters > ringZeroThresholdMeters) {
            minimumActiveRing = 1U;
        }
    }

    const engine::predictiveStreaming::PredictiveStreamingMotion streamingMotion =
        engine::predictiveStreaming::resolveSurfaceExplorerStreamingMotion(explorer);
    const glm::dvec2 horizontalVelocityMetersPerSecond{streamingMotion.velocityMetersPerSecond.x,
                                                       streamingMotion.velocityMetersPerSecond.z};
    const glm::dvec2 horizontalForwardDirection =
        streamingMotion.hasForwardDirection
            ? glm::dvec2{streamingMotion.forwardDirectionUnit.x, streamingMotion.forwardDirectionUnit.z}
            : glm::dvec2{0.0, 0.0};

    const auto computeRingOrigin = [&](const ToroidalClipmapRingState& ring) noexcept {
        const auto halfSide = static_cast<std::int32_t>(ring.gridSide / 2U);
        const double ringHalfExtentMeters = 0.5 * static_cast<double>(ring.gridSide) * ring.cellSpacingMeters;
        // Shift each ring forward along flight velocity by up to 35% of its half-extent (keeping >= 65% behind so
        // the 9.5-cell cross-ring blend zone and Jolt collision bubble always stay deeply inside Ring 0..2).
        engine::predictiveStreaming::PredictiveStreamingParameters ringFocusParameters{};
        ringFocusParameters.baseRadiusMeters = ringHalfExtentMeters;
        ringFocusParameters.safetyBubbleRadiusMeters = 0.35 * ringHalfExtentMeters;
        ringFocusParameters.lookaheadSeconds = 1.5;
        ringFocusParameters.maximumLeadOffsetMeters = 0.35 * ringHalfExtentMeters;
        ringFocusParameters.stationaryViewBiasFraction = 0.0;
        const engine::predictiveStreaming::PredictiveStreamingFocus ringFocus =
            engine::predictiveStreaming::predictStreamingFocusHorizontal(
                explorer.chartMeters, horizontalVelocityMetersPerSecond, horizontalForwardDirection,
                ringFocusParameters);
        const auto centerCellX =
            static_cast<std::int32_t>(std::floor(ringFocus.focusCenterMeters.x / ring.cellSpacingMeters));
        const auto centerCellZ =
            static_cast<std::int32_t>(std::floor(ringFocus.focusCenterMeters.z / ring.cellSpacingMeters));
        return std::pair<std::int32_t, std::int32_t>{centerCellX - halfSide, centerCellZ - halfSide};
    };

    const bool performedReset = forceFullRefresh || !clipmapState.initialized;
    bool preservedStaggeredReanchor = false;
    if (performedReset) {
        bool allActiveRingsInitialized =
            clipmapState.initialized && clipmapState.cpuCells.size() >= sparseSdfClipmapTotalCellCount;
        for (std::uint32_t ringIndex = minimumActiveRing;
             allActiveRingsInitialized && ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
            allActiveRingsInitialized = clipmapState.rings[ringIndex].initialized;
        }
        const bool canPreserveOnReanchor = allowProgressiveStreaming && isSamePlanetChartReanchor &&
                                           allActiveRingsInitialized && previousChartBasis.valid &&
                                           glm::dot(previousChartBasis.upAxis, explorer.up) > 0.99;

        if (canPreserveOnReanchor) {
            const bool basisTranslationOnly = glm::dot(previousChartBasis.eastAxis, explorer.east) > 0.995 &&
                                              glm::dot(previousChartBasis.southAxis, explorer.south) > 0.995;
            if (basisTranslationOnly &&
                detail::tryShiftPreservedClipmapRingOrigins(clipmapState, minimumActiveRing, previousChartBasis,
                                                            explorer, planetRadiusMeters)) {
                preservedStaggeredReanchor = true;
            } else if (!basisTranslationOnly) {
                engine::frameArena::LinearBumpArena& frameArena = engine::frameArena::acquireCurrentThreadFrameArena();
                const engine::frameArena::ScopedFrameArenaCheckpoint reprojectCheckpoint{frameArena};
                auto previousRingSnapshot = engine::frameArena::makeFilledArenaVector<GpuColumnContextCell>(
                    frameArena, sparseSdfClipmapCellsPerRing);
                auto previousMortonEnvelopeTileSnapshot =
                    engine::frameArena::makeFilledArenaVector<ColumnContextSpatialEnvelopeTile>(
                        frameArena, sparseSdfClipmapEnvelopeTilesPerRing);
                for (std::uint32_t ringIndex = minimumActiveRing + 1U; ringIndex < sparseSdfClipmapRingCount;
                     ++ringIndex) {
                    const auto [targetOriginX, targetOriginZ] = computeRingOrigin(clipmapState.rings[ringIndex]);
                    detail::reprojectPreservedClipmapRing(
                        clipmapState, ringIndex, targetOriginX, targetOriginZ, previousChartBasis, explorer,
                        planetRadiusMeters, previousRingSnapshot, previousMortonEnvelopeTileSnapshot, dirtySpansOut);
                }
                preservedStaggeredReanchor = true;
            }
        }

        if (preservedStaggeredReanchor) {
            if (clipmapState.pendingFullRebuildRingMask == 0U) {
                detail::flipInternTablesForPreservedReanchorEpoch(clipmapState);
            }
            clipmapState.previousLocalFlowBounds = {};
            clipmapState.pendingFullRebuildRingMask =
                ((1U << sparseSdfClipmapRingCount) - 1U) & ~((1U << minimumActiveRing) - 1U);
        } else {
            resetColumnContextClipmap(clipmapState);
            tablesChangedOut = true;
        }
    }
    detail::ensureCachedVoronoiColumnStratigraphy(clipmapState, relief, stratigraphyState, hasValidPlanetary);

    for (std::uint32_t frozenRing = 0U; frozenRing < minimumActiveRing; ++frozenRing) {
        clipmapState.rings[frozenRing].initialized = false;
        clipmapState.rings[frozenRing].hasPreservedOriginChartMeters = false;
        clipmapState.pendingFullRebuildRingMask &= ~(1U << frozenRing);
    }

    const ClipmapDirtyChartRectangle currentLocalFlowBounds =
        detail::computeLocalFlowDirtyChartRectangle(explorer, relief, planetRadiusMeters);
    std::array<ClipmapDirtyChartRectangle, 2U> dirtyRectangles{};
    if (!performedReset && localFlowPatchChanged) {
        dirtyRectangles[0U] = clipmapState.previousLocalFlowBounds;
        dirtyRectangles[1U] = currentLocalFlowBounds;
    }
    clipmapState.previousLocalFlowBounds = currentLocalFlowBounds;

    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot* activeLocalFlowOverlay =
        (relief.localFlow && engine::surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*relief.localFlow))
            ? relief.localFlow.get()
            : nullptr;
    engine::surfaceExplorer::SurfaceRelief reliefWithoutLocalFlow = relief;
    reliefWithoutLocalFlow.localFlow = nullptr;

    constexpr std::array<std::uint32_t, sparseSdfClipmapRingCount> staggeredReanchorRingOrder{
        0U, 1U, 2U, 3U, 4U, 5U, 6U, 7U, 8U,
    };
    std::uint32_t selectedPendingRingMaskThisFrame = 0U;
    if (allowProgressiveStreaming && clipmapState.pendingFullRebuildRingMask != 0U) {
        if (!explorer.flying && minimumActiveRing == 0U && (clipmapState.pendingFullRebuildRingMask & 3U) == 3U) {
            selectedPendingRingMaskThisFrame = 3U;
        } else {
            for (const std::uint32_t candidateRing : staggeredReanchorRingOrder) {
                if (candidateRing >= minimumActiveRing &&
                    (clipmapState.pendingFullRebuildRingMask & (1U << candidateRing)) != 0U) {
                    selectedPendingRingMaskThisFrame = 1U << candidateRing;
                    break;
                }
            }
        }
    }

    for (std::uint32_t ringIndex = minimumActiveRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        const std::uint32_t ringBit = 1U << ringIndex;
        const bool ringPendingFullRebuild = (clipmapState.pendingFullRebuildRingMask & ringBit) != 0U;
        if (allowProgressiveStreaming && ringPendingFullRebuild && (selectedPendingRingMaskThisFrame & ringBit) == 0U) {
            continue;
        }
        const bool ringWasUninitialized = !clipmapState.rings[ringIndex].initialized;
        const bool ringForcedRebuild =
            (performedReset && !preservedStaggeredReanchor) || ringPendingFullRebuild || ringWasUninitialized;
        const auto [targetOriginX, targetOriginZ] = computeRingOrigin(clipmapState.rings[ringIndex]);
        detail::evaluateRingDirtyCells(clipmapState, ringIndex, targetOriginX, targetOriginZ, ringForcedRebuild,
                                       ringWasUninitialized, dirtyRectangles, explorer, relief, reliefWithoutLocalFlow,
                                       activeLocalFlowOverlay, planetRadiusMeters, workQueue, dirtySpansOut,
                                       tablesChangedOut);
        if (ringPendingFullRebuild) {
            clipmapState.pendingFullRebuildRingMask &= ~ringBit;
        }
    }

    std::uint32_t effectiveMinimumValidRing = minimumActiveRing;
    while (effectiveMinimumValidRing + 1U < sparseSdfClipmapRingCount &&
           !clipmapState.rings[effectiveMinimumValidRing].initialized) {
        ++effectiveMinimumValidRing;
    }
    std::uint32_t contiguousValidRingCount = effectiveMinimumValidRing;
    for (std::uint32_t ringIndex = effectiveMinimumValidRing; ringIndex < sparseSdfClipmapRingCount; ++ringIndex) {
        if (!clipmapState.rings[ringIndex].initialized) {
            break;
        }
        contiguousValidRingCount = ringIndex + 1U;
    }
    clipmapState.minimumValidRingIndex = effectiveMinimumValidRing;
    clipmapState.maximumValidRingCount = std::max(contiguousValidRingCount, effectiveMinimumValidRing + 1U);

    std::uint32_t totalTranslucent = 0U;
    std::uint32_t totalOpaque = 0U;
    std::uint32_t totalEmission = 0U;
    for (std::uint32_t ringIndex = effectiveMinimumValidRing; ringIndex < clipmapState.maximumValidRingCount;
         ++ringIndex) {
        totalTranslucent += clipmapState.ringTranslucentFluidCellCounts[ringIndex];
        totalOpaque += clipmapState.ringOpaqueFluidCellCounts[ringIndex];
        totalEmission += clipmapState.ringHighEmissionCellCounts[ringIndex];
    }
    clipmapState.hasAnyTranslucentFluidCells = totalTranslucent > 0U;
    clipmapState.hasAnyOpaqueFluidCells = totalOpaque > 0U;
    clipmapState.hasAnyHighEmissionCells = totalEmission > 0U;
}

} // namespace derivean::terrain::sparseSdf
