#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildCoupledSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/BuildNeighborhoodSnapshotGatherTable.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/EvaluateSurfaceFlowOpenBoundaryWaves.hpp"
#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"
#include "surface-flow-patch/fn/PrepareNeighborhoodOwnerOverlays.hpp"
#include "surface-flow-patch/fn/RebalanceAmbientWaveVolume.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] inline bool verifyPureShallowWaterOceanFixRegressions(
    const planetRun::Snapshot& windySnapshot, glm::dvec3 oceanDirection,
    const simulation::time::SimulationClock& baseClock) {
    using namespace surfaceExplorer;
    using namespace surfaceFlowPatch;

    const double radiusMeters = windySnapshot.reference.meanSurfaceRadiusMeters;

    // 1. [P1 #1] Capacity-weighted, border-tapered, doubly-bounded active-set rebalancing:
    //    (a) 0.02 m shallow beach & 0.001 penumbra cells obey strict [-0.40*e*h, +0.65*e*h] bounds with < 1e-12 m^3
    //        volume error and zero 16x beach lift;
    //    (b) Two independently initialized adjacent 128 m open-ocean tiles on a long swell (T = 14 s) keep border rim
    //        cells unshifted for exact 0.000 m rebalancing seam step.
    {
        // 1a. Direct active-set rebalance check with 0.02 m beach, 0.001 penumbra, deep ocean interior, and failure
        //     rollback on invalid NaN entry.
        std::vector<double> syntheticDeltas(6U, 0.0);
        std::vector<surfaceFlowPatch::detail::AmbientWaveRebalanceEntry> syntheticEntries{
            {.cellIndex = 0U,
             .areaSquareMeters = 4.0,
             .lowerBoundMeters = -0.40 * 1.0 * 0.02,
             .upperBoundMeters = 0.65 * 1.0 * 0.02,
             .baseShiftFactorMeters = 1.0 * 0.02,
             .interiorBorderTaper = 1.0},
            {.cellIndex = 1U,
             .areaSquareMeters = 4.0,
             .lowerBoundMeters = -0.40 * 0.001 * 6.0,
             .upperBoundMeters = 0.65 * 0.001 * 6.0,
             .baseShiftFactorMeters = 0.001 * 4.0,
             .interiorBorderTaper = 1.0},
            {.cellIndex = 2U,
             .areaSquareMeters = 4.0,
             .lowerBoundMeters = -0.40 * 1.0 * 16.0,
             .upperBoundMeters = 0.65 * 1.0 * 16.0,
             .baseShiftFactorMeters = 1.0 * 4.0,
             .interiorBorderTaper = 0.0},
            {.cellIndex = 3U,
             .areaSquareMeters = 4.0,
             .lowerBoundMeters = -0.40 * 1.0 * 16.0,
             .upperBoundMeters = 0.65 * 1.0 * 16.0,
             .baseShiftFactorMeters = 1.0 * 4.0,
             .interiorBorderTaper = 1.0},
            {.cellIndex = 4U,
             .areaSquareMeters = 4.0,
             .lowerBoundMeters = -0.40 * 1.0 * 16.0,
             .upperBoundMeters = 0.65 * 1.0 * 16.0,
             .baseShiftFactorMeters = 1.0 * 4.0,
             .interiorBorderTaper = 1.0},
            {.cellIndex = 5U,
             .areaSquareMeters = 4.0,
             .lowerBoundMeters = -0.40 * 1.0 * 16.0,
             .upperBoundMeters = 0.65 * 1.0 * 16.0,
             .baseShiftFactorMeters = 1.0 * 4.0,
             .interiorBorderTaper = 1.0},
        };
        syntheticDeltas[0U] = -0.005;
        syntheticDeltas[1U] = -0.001;
        syntheticDeltas[2U] = -1.25;
        syntheticDeltas[3U] = -1.25;
        syntheticDeltas[4U] = -1.25;
        syntheticDeltas[5U] = -1.25;
        const bool syntheticConverged =
            surfaceFlowPatch::detail::rebalanceAmbientWaveElevationDeltas(syntheticEntries, syntheticDeltas);
        const double syntheticResidual = std::abs(
            surfaceFlowPatch::detail::evaluateAmbientWaveResidualVolumeCubicMeters(syntheticEntries, syntheticDeltas));
        std::vector<double> invalidDeltas = syntheticDeltas;
        invalidDeltas[3U] = std::numeric_limits<double>::quiet_NaN();
        const bool rejectedNonFinite =
            !surfaceFlowPatch::detail::rebalanceAmbientWaveElevationDeltas(syntheticEntries, invalidDeltas);
        if (!syntheticConverged || !rejectedNonFinite || !(syntheticResidual < 1.0e-12) ||
            syntheticDeltas[0U] < -0.40 * 0.02 || syntheticDeltas[0U] > 0.65 * 0.02 ||
            syntheticDeltas[1U] < -0.40 * 0.001 * 6.0 || syntheticDeltas[1U] > 0.65 * 0.001 * 6.0 ||
            std::abs(syntheticDeltas[2U] - (-1.25)) > 1.0e-12) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: active-set rebalance bounds/border-taper failed "
                         "(converged=%d rejectedNonFinite=%d residual=%.3e beach=%.5f penumbra=%.6f border=%.5f)\n",
                         syntheticConverged ? 1 : 0, rejectedNonFinite ? 1 : 0, syntheticResidual, syntheticDeltas[0U],
                         syntheticDeltas[1U], syntheticDeltas[2U]);
            return false;
        }

        // 1b. Two adjacent open-ocean tiles on a long swell (T = 14 s) + shallow beach / penumbra tile.
        const WorldSurfaceFlowTileKey baseKey = quantizeWorldSurfaceFlowTileKey(
            windySnapshot.runIdentity, windySnapshot.revision(), oceanDirection, radiusMeters);
        WorldSurfaceFlowTileKey westKey = baseKey;
        WorldSurfaceFlowTileKey eastKey = resolveCardinalNeighborTileKey(westKey, TileBorderSide::East, radiusMeters);
        if (!(westKey < eastKey) || westKey.cubeFaceIndex != eastKey.cubeFaceIndex) {
            westKey = resolveCardinalNeighborTileKey(baseKey, TileBorderSide::West, radiusMeters);
            eastKey = baseKey;
        }
        auto buildUniformOceanTile = [&](const WorldSurfaceFlowTileKey& tileKey) {
            LocalSurfaceFlowPatch tile{};
            tile.tileKey = tileKey;
            tile.enableAstronomicalForcing = false;
            tile.enableOpenBoundaryOceanWaves = true;
            const glm::dvec3 tileCenter = computeWorldSurfaceFlowTileCenterDirection(tileKey, radiusMeters);
            initializeLocalSurfaceFlowPatch(tile, windySnapshot, tileCenter, baseClock, nullptr, 0U, false, false,
                                            nullptr, nullptr, false);
            for (auto& cell : tile.state.cells) {
                cell.bedElevationMeters = -16.0;
                cell.mobileDepthMeters = 16.0;
                cell.liquidMassFraction = 1.0;
            }
            tile.cellSubmergedAbyssalDepthsMeters.assign(tile.state.cells.size(), 0.0);
            tile.oceanWaveForcing.significantWaveHeightMeters = 3.0;
            tile.oceanWaveForcing.peakWavePeriodSeconds = 14.0;
            tile.oceanWaveForcing.dominantWaveDirectionUnit = tile.eastAxisUnit;
            tile.oceanWaveForcing.valid = true;
            return tile;
        };

        LocalSurfaceFlowPatch westTile = buildUniformOceanTile(westKey);
        LocalSurfaceFlowPatch eastTile = buildUniformOceanTile(eastKey);
        const std::uint32_t side = westTile.gridSideCells;
        std::vector<double> expectedWestEastRim(side, 0.0);
        std::vector<double> expectedEastWestRim(side, 0.0);
        for (std::uint32_t row = 0U; row < side; ++row) {
            const std::size_t westCellIndex = static_cast<std::size_t>(row) * side + (side - 1U);
            const std::size_t eastCellIndex = static_cast<std::size_t>(row) * side;
            glm::dvec3 unusedFlux{0.0, 0.0, 0.0};
            static_cast<void>(evaluateBoundedPatchOceanWaveCellSample(westTile, westTile.state.cells[westCellIndex],
                                                                      westCellIndex, 0.0, expectedWestEastRim[row],
                                                                      unusedFlux));
            static_cast<void>(evaluateBoundedPatchOceanWaveCellSample(eastTile, eastTile.state.cells[eastCellIndex],
                                                                      eastCellIndex, 0.0, expectedEastWestRim[row],
                                                                      unusedFlux));
        }
        initializePatchAmbientOceanWaves(westTile);
        initializePatchAmbientOceanWaves(eastTile);

        world::CompensatedSum westDeltaVolumeSum{};
        world::CompensatedSum eastDeltaVolumeSum{};
        for (std::size_t cellIndex = 0U; cellIndex < westTile.state.cells.size(); ++cellIndex) {
            world::accumulate(westDeltaVolumeSum, westTile.sharedGraph->cellAreasSquareMeters[cellIndex] *
                                                      (westTile.state.cells[cellIndex].mobileDepthMeters - 16.0));
            world::accumulate(eastDeltaVolumeSum, eastTile.sharedGraph->cellAreasSquareMeters[cellIndex] *
                                                      (eastTile.state.cells[cellIndex].mobileDepthMeters - 16.0));
        }
        double maximumSeamShiftErrorMeters = 0.0;
        for (std::uint32_t row = 0U; row < side; ++row) {
            const std::size_t westCellIndex = static_cast<std::size_t>(row) * side + (side - 1U);
            const std::size_t eastCellIndex = static_cast<std::size_t>(row) * side;
            const double westActualDelta = westTile.state.cells[westCellIndex].mobileDepthMeters - 16.0;
            const double eastActualDelta = eastTile.state.cells[eastCellIndex].mobileDepthMeters - 16.0;
            maximumSeamShiftErrorMeters =
                std::max(maximumSeamShiftErrorMeters, std::max(std::abs(westActualDelta - expectedWestEastRim[row]),
                                                               std::abs(eastActualDelta - expectedEastWestRim[row])));
        }
        if (!westTile.initializedWithAmbientOceanWaves || !eastTile.initializedWithAmbientOceanWaves ||
            !(std::abs(world::combined(westDeltaVolumeSum)) < 1.0e-12) ||
            !(std::abs(world::combined(eastDeltaVolumeSum)) < 1.0e-12) || !(maximumSeamShiftErrorMeters < 1.0e-12)) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: 2-tile long-swell seam continuity/volume failed "
                         "(dVWest=%.3e dVEast=%.3e maxSeamShift=%.3e)\n",
                         std::abs(world::combined(westDeltaVolumeSum)), std::abs(world::combined(eastDeltaVolumeSum)),
                         maximumSeamShiftErrorMeters);
            return false;
        }

        // 1c. Shallow beach (0.02 m & 0.06 m) + partial-headland penumbra full-tile bounds & volume conservation.
        LocalSurfaceFlowPatch coastalTile = buildUniformOceanTile(westKey);
        std::vector<double> initialDepths(coastalTile.state.cells.size(), 16.0);
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                auto& cell = coastalTile.state.cells[cellIndex];
                if (column >= 24U && column <= 27U && row >= 16U && row <= 48U) {
                    cell.bedElevationMeters = 4.0;
                    cell.mobileDepthMeters = 0.0;
                    cell.liquidMassFraction = 0.0;
                } else if (column == side - 2U) {
                    cell.bedElevationMeters = -0.06;
                    cell.mobileDepthMeters = 0.06;
                } else if (column == side - 1U) {
                    cell.bedElevationMeters = -0.02;
                    cell.mobileDepthMeters = 0.02;
                }
                initialDepths[cellIndex] = cell.mobileDepthMeters;
            }
        }
        initializePatchAmbientOceanWaves(coastalTile);
        world::CompensatedSum coastalDeltaVolume{};
        double maximumShallowLiftMeters = 0.0;
        double maximumUltraShallowDeltaMeters = 0.0;
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const double deltaMeters =
                    coastalTile.state.cells[cellIndex].mobileDepthMeters - initialDepths[cellIndex];
                world::accumulate(coastalDeltaVolume,
                                  coastalTile.sharedGraph->cellAreasSquareMeters[cellIndex] * deltaMeters);
                if (column == side - 2U) {
                    maximumShallowLiftMeters = std::max(maximumShallowLiftMeters, deltaMeters);
                    if (deltaMeters < -0.40 * 0.06 - 1.0e-12 || deltaMeters > 0.65 * 0.06 + 1.0e-12) {
                        std::fprintf(stderr,
                                     "[FAIL] PureSweFixRegressions: 0.06 m beach cell exceeded bounds (delta=%.5f)\n",
                                     deltaMeters);
                        return false;
                    }
                }
                if (column == side - 1U) {
                    maximumUltraShallowDeltaMeters = std::max(maximumUltraShallowDeltaMeters, std::abs(deltaMeters));
                }
            }
        }
        if (!coastalTile.initializedWithAmbientOceanWaves ||
            !(std::abs(world::combined(coastalDeltaVolume)) < 1.0e-12) ||
            !(maximumShallowLiftMeters <= 0.65 * 0.06 + 1.0e-12) || maximumUltraShallowDeltaMeters != 0.0) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: coastal beach bounds/volume failed "
                         "(dV=%.3e maxShallowLift=%.5f maxUltraShallow=%.5f)\n",
                         std::abs(world::combined(coastalDeltaVolume)), maximumShallowLiftMeters,
                         maximumUltraShallowDeltaMeters);
            return false;
        }

        // 2. [P1 #2] Enclosed lagoon crossed by a coupled seam gets exact 0.0 ambient discharge, while exposed open
        //    ocean slots on the same seam get non-zero unperturbed-depth ambient discharge + lossless archive/restore.
        LocalSurfaceFlowPatch lagoonWest = buildUniformOceanTile(westKey);
        LocalSurfaceFlowPatch lagoonEast = buildUniformOceanTile(eastKey);
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const bool isWestWall =
                    (column == 48U && row >= 26U && row <= 38U) || ((row == 26U || row == 38U) && column >= 48U);
                const bool isEastWall =
                    (column == 15U && row >= 26U && row <= 38U) || ((row == 26U || row == 38U) && column <= 15U);
                if (isWestWall) {
                    lagoonWest.state.cells[cellIndex].bedElevationMeters = 4.0;
                    lagoonWest.state.cells[cellIndex].mobileDepthMeters = 0.0;
                    lagoonWest.state.cells[cellIndex].liquidMassFraction = 0.0;
                }
                if (isEastWall) {
                    lagoonEast.state.cells[cellIndex].bedElevationMeters = 4.0;
                    lagoonEast.state.cells[cellIndex].mobileDepthMeters = 0.0;
                    lagoonEast.state.cells[cellIndex].liquidMassFraction = 0.0;
                }
            }
        }
        // Close the shared seam borders inside the lagoon box on each tile's own connectivity flood so rows 27..37
        // along West's East border and East's West border represent a leeward/enclosed lagoon cavity behind rock walls.
        for (std::uint32_t row = 22U; row <= 42U; ++row) {
            for (std::uint32_t column = 44U; column <= 46U; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                lagoonWest.state.cells[cellIndex].bedElevationMeters = 4.0;
                lagoonWest.state.cells[cellIndex].mobileDepthMeters = 0.0;
                lagoonWest.state.cells[cellIndex].liquidMassFraction = 0.0;
            }
        }
        lagoonWest.oceanWaveForcing.dominantWaveDirectionUnit = lagoonWest.eastAxisUnit;
        lagoonEast.oceanWaveForcing.dominantWaveDirectionUnit = lagoonEast.eastAxisUnit;
        // Also shelter lagoonEast's western lagoon rim from westward rays (wave comes from West -> East, so West
        // border is upwind on lagoonEast unless blocked by a headland or enclosed ring). Enclose rows 27..37 on both
        // tiles with full dry rings except leave rows 29..35 wet on the seam while keeping exposure == 0 via wall on
        // the outer rim (row 26, row 38, and column 48 on west; for east, put a wall on column 15 & rows 26, 38 and
        // test both leeward shadow on west + enclosed cavity on east).
        initializePatchAmbientOceanWaves(lagoonWest);
        initializePatchAmbientOceanWaves(lagoonEast);
        // Verify lagoonWest's East border organically attains exact 0.0 exposure in the leeward shadow of the rock wall
        // (rows 29..35) without manual override, then zero lagoonEast's matching lagoon rim to emulate a sealed seam.
        for (std::uint32_t row = 29U; row <= 35U; ++row) {
            const std::size_t westBorderSlot = borderAmbientWaveSlotIndex(TileBorderSide::East, row, side);
            if (lagoonWest.initialBorderAmbientWaveState.initialBorderWaveExposureFraction[westBorderSlot] != 0.0f) {
                std::fprintf(
                    stderr,
                    "[FAIL] PureSweFixRegressions: expected organic leeward shadow 0.0 border exposure "
                    "(row=%u exposure=%.5f)\n",
                    row,
                    static_cast<double>(
                        lagoonWest.initialBorderAmbientWaveState.initialBorderWaveExposureFraction[westBorderSlot]));
                return false;
            }
            const std::size_t eastBorderSlot = borderAmbientWaveSlotIndex(TileBorderSide::West, row, side);
            lagoonEast.initialBorderAmbientWaveState.initialBorderWaveExposureFraction[eastBorderSlot] = 0.0f;
        }
        const double tileStrideMeters = static_cast<double>(side) * lagoonWest.cellSpacingMeters;
        const auto seamDescriptor = resolveSharedTileSeamDescriptor(westKey, eastKey, radiusMeters, tileStrideMeters);
        std::vector<double> coupledSeamDischarges;
        LocalAstronomicalTidalForcing zeroTidalForcing{};
        if (!seamDescriptor) {
            std::fprintf(stderr, "[FAIL] PureSweFixRegressions: failed to resolve shared tile seam descriptor\n");
            return false;
        }
        initializeCoupledSeamDischarges(lagoonWest, lagoonEast, *seamDescriptor, zeroTidalForcing,
                                        coupledSeamDischarges);
        double maximumShelteredSeamDischarge = 0.0;
        for (std::uint32_t row = 29U; row <= 35U; ++row) {
            maximumShelteredSeamDischarge =
                std::max(maximumShelteredSeamDischarge, std::abs(coupledSeamDischarges[row]));
        }
        double maximumExposedSeamDischarge = 0.0;
        for (std::uint32_t row = 2U; row <= 12U; ++row) {
            maximumExposedSeamDischarge = std::max(maximumExposedSeamDischarge, std::abs(coupledSeamDischarges[row]));
        }
        const ArchivedSurfaceFlowTileState archivedWest = archiveLocalSurfaceFlowPatch(westTile, 1U, nullptr);
        LocalSurfaceFlowPatch restoredWest{};
        const bool restoredBorderStateValid =
            restoreArchivedSurfaceFlowTile(restoredWest, archivedWest, windySnapshot, nullptr, false) &&
            restoredWest.initialBorderAmbientWaveState.initialBorderWaveExposureFraction ==
                westTile.initialBorderAmbientWaveState.initialBorderWaveExposureFraction &&
            restoredWest.initialBorderAmbientWaveState.initialBorderUnperturbedDepthMeters ==
                westTile.initialBorderAmbientWaveState.initialBorderUnperturbedDepthMeters;
        if (maximumShelteredSeamDischarge != 0.0 || !(maximumExposedSeamDischarge > 0.01) ||
            !restoredBorderStateValid) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: coupled seam exposure masking or archive failed "
                         "(shelteredDischarge=%.3e exposedDischarge=%.4f archiveValid=%d)\n",
                         maximumShelteredSeamDischarge, maximumExposedSeamDischarge, restoredBorderStateValid ? 1 : 0);
            return false;
        }

        // 4. [P2 #4] Interior tile-seam velocity reconstruction via prepareNeighborhoodOwnerOverlays uses
        //    store.seamEdgeDischargesSquareMetersPerSecond (exact continuous velocity across ±64 m seam).
        PersistentSurfaceFlowStore seamVelocityStore{};
        seamVelocityStore.sourceRunIdentity = westKey.sourceRunIdentity;
        seamVelocityStore.sourceMatterRevision = westKey.sourceMatterRevision;
        LocalSurfaceFlowPatch seamWest = buildUniformOceanTile(westKey);
        LocalSurfaceFlowPatch seamEast = buildUniformOceanTile(eastKey);
        for (auto& cell : seamWest.state.cells) {
            cell.bedElevationMeters = -4.0;
            cell.mobileDepthMeters = 4.0;
        }
        for (auto& cell : seamEast.state.cells) {
            cell.bedElevationMeters = -4.0;
            cell.mobileDepthMeters = 4.0;
        }
        seamWest.state.edgeUnitDischargesSquareMetersPerSecond.assign(seamWest.sharedGraph->edges.size(), 0.0);
        seamEast.state.edgeUnitDischargesSquareMetersPerSecond.assign(seamEast.sharedGraph->edges.size(), 0.0);
        seamWest.completedCanonicalSubsteps = 1U;
        seamEast.completedCanonicalSubsteps = 1U;
        seamWest.localElapsedSeconds = 0.05;
        seamEast.localElapsedSeconds = 0.05;
        seamVelocityStore.tiles[westKey].patch = std::move(seamWest);
        seamVelocityStore.tiles[eastKey].patch = std::move(seamEast);
        seamVelocityStore.seamEdgeDischargesSquareMetersPerSecond[seamDescriptor->seamKey].assign(side, 8.0);

        auto& activeWestPatch = seamVelocityStore.tiles.at(westKey).patch;
        ensureNeighborhoodSnapshotGatherTable(activeWestPatch, defaultLocalFlowSnapshotGridSideCells,
                                              0.5 * defaultLocalFlowSnapshotGridSideCells *
                                                  activeWestPatch.cellSpacingMeters);
        const PreparedNeighborhoodOwnerOverlays prepared =
            prepareNeighborhoodOwnerOverlays(seamVelocityStore, activeWestPatch, nullptr);
        const auto& gatherTable = activeWestPatch.neighborhoodGatherTable;
        std::size_t westOwnerOffset = std::numeric_limits<std::size_t>::max();
        std::size_t eastOwnerOffset = std::numeric_limits<std::size_t>::max();
        for (std::size_t slot = 0U; slot < gatherTable.ownerTileKeys.size(); ++slot) {
            if (gatherTable.ownerTileKeys[slot] == westKey) {
                westOwnerOffset = prepared.ownerOverlayOffsets[slot];
            } else if (gatherTable.ownerTileKeys[slot] == eastKey) {
                eastOwnerOffset = prepared.ownerOverlayOffsets[slot];
            }
        }
        if (westOwnerOffset == std::numeric_limits<std::size_t>::max() ||
            eastOwnerOffset == std::numeric_limits<std::size_t>::max()) {
            std::fprintf(stderr, "[FAIL] PureSweFixRegressions: missing west/east owner overlays in seam test\n");
            return false;
        }
        const std::size_t westSeamCell = static_cast<std::size_t>(side / 2U) * side + (side - 1U);
        const std::size_t eastSeamCell = static_cast<std::size_t>(side / 2U) * side;
        const float westSeamVelocityEast =
            gatherTable.ownerOverlayScratch[westOwnerOffset + westSeamCell].surfaceVelocityEastMetersPerSecond;
        const float eastSeamVelocityEast =
            gatherTable.ownerOverlayScratch[eastOwnerOffset + eastSeamCell].surfaceVelocityEastMetersPerSecond;
        // Internal adjacent edge is 0.0 and seam edge is 8.0 on h = 4.0 m -> centered q = 4.0 -> u_E = +1.0 m/s!
        if (std::abs(westSeamVelocityEast - 1.0f) > 1.0e-4f || std::abs(eastSeamVelocityEast - 1.0f) > 1.0e-4f) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: interior seam velocity dropped seam discharges "
                         "(westSeamU=%.4f eastSeamU=%.4f expected=1.0000)\n",
                         static_cast<double>(westSeamVelocityEast), static_cast<double>(eastSeamVelocityEast));
            return false;
        }
    }

    // 3. [P2 #3] Exact wet-mask cache determinism: 1x2.0 s vs 20x0.10 s produce bitwise identical exposure, and a
    //    single 1-cell emerging barrier invalidates the cache immediately.
    {
        constexpr std::uint32_t side = 64U;
        constexpr std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        PatchOceanWaveForcingState eastForcing{};
        eastForcing.valid = true;
        eastForcing.dominantWaveDirectionUnit = {1.0, 0.0, 0.0};
        auto buildCoastalSnapshot = [&](double elapsedSeconds, bool closeOneCellGap) {
            LocalSurfaceFlowSnapshot snapshot{};
            snapshot.fluidKind = SurfaceFlowFluidKind::Water;
            snapshot.centerDirectionUnit = {0.0, 1.0, 0.0};
            snapshot.eastAxisUnit = {1.0, 0.0, 0.0};
            snapshot.southAxisUnit = {0.0, 0.0, 1.0};
            snapshot.planetRadiusMeters = radiusMeters;
            snapshot.gridSideCells = side;
            snapshot.cellSpacingMeters = 2.0;
            snapshot.halfExtentMeters = 64.0;
            snapshot.worldCrustSeed = 313U;
            snapshot.sessionElapsedSeconds = elapsedSeconds;
            snapshot.surfaceElevationMeters.assign(cellCount, 0.0);
            snapshot.mobileDepthMeters.assign(cellCount, 4.0f);
            for (std::uint32_t index = 20U; index <= 44U; ++index) {
                snapshot.mobileDepthMeters[static_cast<std::size_t>(20U) * side + index] = 0.0f;
                snapshot.mobileDepthMeters[static_cast<std::size_t>(44U) * side + index] = 0.0f;
                snapshot.mobileDepthMeters[static_cast<std::size_t>(index) * side + 20U] = 0.0f;
                snapshot.mobileDepthMeters[static_cast<std::size_t>(index) * side + 44U] = 0.0f;
            }
            snapshot.mobileDepthMeters[static_cast<std::size_t>(32U) * side + 20U] = closeOneCellGap ? 0.04f : 0.06f;
            return snapshot;
        };

        LocalSurfaceFlowSnapshot multiStepSnapshot = buildCoastalSnapshot(0.0, false);
        for (int step = 1; step <= 20; ++step) {
            multiStepSnapshot = buildCoastalSnapshot(0.10 * static_cast<double>(step), step >= 10);
            computeSnapshotWaveExposureAndFoam(eastForcing, multiStepSnapshot);
        }
        LocalSurfaceFlowSnapshot singleStepSnapshot = buildCoastalSnapshot(2.0, true);
        computeSnapshotWaveExposureAndFoam(eastForcing, singleStepSnapshot);

        LocalSurfaceFlowSnapshot openGapSnapshot = buildCoastalSnapshot(0.0, false);
        computeSnapshotWaveExposureAndFoam(eastForcing, openGapSnapshot);
        LocalSurfaceFlowSnapshot closedOneCellSnapshot = buildCoastalSnapshot(0.05, true);
        computeSnapshotWaveExposureAndFoam(eastForcing, closedOneCellSnapshot);
        const std::size_t lagoonCenterIndex = static_cast<std::size_t>(32U) * side + 32U;
        if (multiStepSnapshot.waveExposureFraction != singleStepSnapshot.waveExposureFraction ||
            !(openGapSnapshot.waveExposureFraction[lagoonCenterIndex] > 0.0f) ||
            closedOneCellSnapshot.waveExposureFraction[lagoonCenterIndex] != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: exact wet-mask cache determinism or 1-cell barrier failed "
                         "(bitExact=%d open=%.5f closed=%.5f)\n",
                         multiStepSnapshot.waveExposureFraction == singleStepSnapshot.waveExposureFraction ? 1 : 0,
                         static_cast<double>(openGapSnapshot.waveExposureFraction[lagoonCenterIndex]),
                         static_cast<double>(closedOneCellSnapshot.waveExposureFraction[lagoonCenterIndex]));
            return false;
        }
    }

    // 5. [Visual Defect #2 & P3] Non-breaking deep-ocean swell (H = 2.0 m, T = 8.0 s, h = 16 m) produces exact 0.0
    //    breaking foam, steep shallow shoaling breaker generates > 0.5 foam that advects and decays, and
    //    stepLocalSurfaceFlowPatch advances breaking foam even when enableThermalEvolution = true.
    {
        constexpr std::uint32_t side = 64U;
        constexpr std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        constexpr std::size_t edgeCount = 2U * static_cast<std::size_t>(side) * static_cast<std::size_t>(side - 1U);
        constexpr double spacingMeters = 2.0;
        constexpr double gravityMetersPerSecondSquared = 9.81;

        LocalSurfaceFlowPatch deepSwellPatch{};
        deepSwellPatch.fluidKind = SurfaceFlowFluidKind::Water;
        deepSwellPatch.gridSideCells = side;
        deepSwellPatch.cellSpacingMeters = spacingMeters;
        deepSwellPatch.state.cells.resize(cellCount);
        deepSwellPatch.state.edgeUnitDischargesSquareMetersPerSecond.assign(edgeCount, 0.0);
        deepSwellPatch.cellBreakingFoamFraction.assign(cellCount, 0.0f);
        const double deepDepthMeters = 16.0;
        const double waveAmplitudeMeters = 1.0;
        const double celerityMetersPerSecond = std::sqrt(gravityMetersPerSecondSquared * deepDepthMeters);
        const double wavelengthMeters = celerityMetersPerSecond * 8.0;
        const double wavenumberPerMeter = (2.0 * std::numbers::pi) / wavelengthMeters;
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const double columnPositionMeters = (static_cast<double>(column) + 0.5) * spacingMeters;
                const double surfaceElevationDeltaMeters =
                    waveAmplitudeMeters * std::sin(wavenumberPerMeter * columnPositionMeters);
                auto& cell = deepSwellPatch.state.cells[static_cast<std::size_t>(row) * side + column];
                cell.bedElevationMeters = -deepDepthMeters;
                cell.mobileDepthMeters = deepDepthMeters + surfaceElevationDeltaMeters;
                cell.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
            }
            for (std::uint32_t column = 0U; column + 1U < side; ++column) {
                const double edgePositionMeters = static_cast<double>(column + 1U) * spacingMeters;
                const double edgeElevationDeltaMeters =
                    waveAmplitudeMeters * std::sin(wavenumberPerMeter * edgePositionMeters);
                deepSwellPatch.state
                    .edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(row, column, side)] =
                    celerityMetersPerSecond * edgeElevationDeltaMeters;
            }
        }
        std::vector<float> foamScratch;
        for (int step = 0; step < 20; ++step) {
            advanceTileBreakingFoamFraction(deepSwellPatch, 0.05, foamScratch);
        }
        float maximumDeepSwellFoam = 0.0f;
        for (const float foam : deepSwellPatch.cellBreakingFoamFraction) {
            maximumDeepSwellFoam = std::max(maximumDeepSwellFoam, foam);
        }

        // Shallow shoaling breaker: steep multi-cell face (slope 0.35 on h = 0.8 m) + shoreward advection + decay.
        LocalSurfaceFlowPatch shoalingBreakerPatch{};
        shoalingBreakerPatch.fluidKind = SurfaceFlowFluidKind::Water;
        shoalingBreakerPatch.gridSideCells = side;
        shoalingBreakerPatch.cellSpacingMeters = spacingMeters;
        shoalingBreakerPatch.state.cells.resize(cellCount);
        shoalingBreakerPatch.state.edgeUnitDischargesSquareMetersPerSecond.assign(edgeCount, 0.0);
        shoalingBreakerPatch.cellBreakingFoamFraction.assign(cellCount, 0.0f);
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                auto& cell = shoalingBreakerPatch.state.cells[static_cast<std::size_t>(row) * side + column];
                cell.bedElevationMeters = -0.60;
                const double rampElevationDeltaMeters = column <= 20U ? 0.0 : (column == 21U ? 0.70 : 1.40);
                cell.mobileDepthMeters = 0.60 + rampElevationDeltaMeters;
                cell.gravityMetersPerSecondSquared = gravityMetersPerSecondSquared;
            }
            for (std::uint32_t column = 0U; column + 1U < side; ++column) {
                shoalingBreakerPatch.state
                    .edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(row, column, side)] = 1.6;
            }
        }
        advanceTileBreakingFoamFraction(shoalingBreakerPatch, 0.05, foamScratch);
        const std::size_t breakerFaceIndex = static_cast<std::size_t>(32U) * side + 21U;
        const float initialBreakerFoam = shoalingBreakerPatch.cellBreakingFoamFraction[breakerFaceIndex];
        for (auto& cell : shoalingBreakerPatch.state.cells) {
            cell.bedElevationMeters = -4.0;
            cell.mobileDepthMeters = 4.0;
        }
        for (int step = 0; step < 10; ++step) {
            advanceTileBreakingFoamFraction(shoalingBreakerPatch, 0.05, foamScratch);
        }
        const float decayedBreakerFoam = shoalingBreakerPatch.cellBreakingFoamFraction[breakerFaceIndex];
        const float advectedDownwindBreakerFoam =
            shoalingBreakerPatch.cellBreakingFoamFraction[static_cast<std::size_t>(32U) * side + 22U];

        // P3 advisory check: standalone water patch advances breaking foam even when enableThermalEvolution is true.
        LocalSurfaceFlowPatch thermalWaterPatch{};
        thermalWaterPatch.enableAstronomicalForcing = false;
        thermalWaterPatch.enableOpenBoundaryOceanWaves = false;
        initializeLocalSurfaceFlowPatch(thermalWaterPatch, windySnapshot, oceanDirection, baseClock, nullptr, 0U, false,
                                        false, nullptr, nullptr, false);
        thermalWaterPatch.solverConfiguration.enableThermalEvolution = true;
        const std::size_t centerCell =
            static_cast<std::size_t>(thermalWaterPatch.gridSideCells / 2U) * thermalWaterPatch.gridSideCells +
            (thermalWaterPatch.gridSideCells / 2U);
        thermalWaterPatch.cellBreakingFoamFraction[centerCell] = 1.0f;
        const auto thermalStepLedger = stepLocalSurfaceFlowPatch(thermalWaterPatch, baseClock, 0.25);
        const float foamAfterThermalStep = thermalWaterPatch.cellBreakingFoamFraction[centerCell];
        if (maximumDeepSwellFoam != 0.0f || !(initialBreakerFoam > 0.50f) ||
            !(decayedBreakerFoam < initialBreakerFoam) || !(advectedDownwindBreakerFoam > 0.07f * initialBreakerFoam) ||
            !thermalStepLedger || !(foamAfterThermalStep < 0.96f)) {
            std::fprintf(stderr,
                         "[FAIL] PureSweFixRegressions: breaking foam deep-zero/shoaling/thermal check failed "
                         "(deepMax=%.5f breaker=%.4f decayed=%.4f downwind=%.4f thermalFoam=%.4f)\n",
                         static_cast<double>(maximumDeepSwellFoam), static_cast<double>(initialBreakerFoam),
                         static_cast<double>(decayedBreakerFoam), static_cast<double>(advectedDownwindBreakerFoam),
                         static_cast<double>(foamAfterThermalStep));
            return false;
        }
    }

    return true;
}

} // namespace derivean::engine::test
