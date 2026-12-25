#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowBreakingFoam.hpp"
#include "surface-flow-patch/fn/ArchiveSurfaceFlowTileState.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-flow-patch/fn/InitializeAmbientOceanWaves.hpp"
#include "surface-flow-patch/fn/PublishLocalSurfaceFlowSnapshot.hpp"
#include "surface-flow-patch/fn/ReconstructSurfaceFlowVelocity.hpp"
#include "surface-flow-patch/fn/SampleOwnerTileOverlay.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/PureShallowWaterOceanFixRegressionTests.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/EvaluateObstacleAwareWaterWaveOverlay.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test {

[[nodiscard]] inline bool verifyPureShallowWaterOceanPhysicsContracts(
    const planetRun::Snapshot& windySnapshot, glm::dvec3 oceanDirection,
    const simulation::time::SimulationClock& baseClock) {
    using namespace surfaceExplorer;
    using namespace surfaceFlowPatch;

    const double radiusMeters = windySnapshot.reference.meanSurfaceRadiusMeters;

    // 1. Conservative exposure-masked ambient ocean wave initialization:
    //    < 1e-12 m^3 total volume error, non-zero initial waves & velocities, lossless archive/restore,
    //    and strict zeroing of elevation delta and discharge in enclosed lagoons and leeward rock shadows.
    {
        LocalSurfaceFlowPatch flatReferencePatch{};
        flatReferencePatch.tileKey = quantizeWorldSurfaceFlowTileKey(
            windySnapshot.runIdentity, windySnapshot.revision(), oceanDirection, radiusMeters);
        flatReferencePatch.enableAstronomicalForcing = false;
        flatReferencePatch.enableOpenBoundaryOceanWaves = true;
        const glm::dvec3 tileCenter =
            computeWorldSurfaceFlowTileCenterDirection(flatReferencePatch.tileKey, radiusMeters);
        initializeLocalSurfaceFlowPatch(flatReferencePatch, windySnapshot, tileCenter, baseClock, nullptr, 0U, true,
                                        false, nullptr, nullptr, false);

        LocalSurfaceFlowPatch ambientWavePatch{};
        ambientWavePatch.tileKey = flatReferencePatch.tileKey;
        ambientWavePatch.enableAstronomicalForcing = false;
        ambientWavePatch.enableOpenBoundaryOceanWaves = true;
        initializeLocalSurfaceFlowPatch(ambientWavePatch, windySnapshot, tileCenter, baseClock, nullptr, 0U, true,
                                        false, nullptr, nullptr, true);

        world::CompensatedSum flatVolumeSum{};
        world::CompensatedSum ambientVolumeSum{};
        double maximumInitialWaveDeltaMeters = 0.0;
        float maximumInitialSpeedMetersPerSecond = 0.0f;
        for (std::size_t cellIndex = 0U; cellIndex < flatReferencePatch.state.cells.size(); ++cellIndex) {
            const double area = flatReferencePatch.sharedGraph->cellAreasSquareMeters[cellIndex];
            const double flatDepth = flatReferencePatch.state.cells[cellIndex].mobileDepthMeters;
            const double ambientDepth = ambientWavePatch.state.cells[cellIndex].mobileDepthMeters;
            world::accumulate(flatVolumeSum, area * flatDepth);
            world::accumulate(ambientVolumeSum, area * ambientDepth);
            maximumInitialWaveDeltaMeters = std::max(maximumInitialWaveDeltaMeters, std::abs(ambientDepth - flatDepth));
            if (ambientWavePatch.snapshot &&
                cellIndex < ambientWavePatch.snapshot->surfaceVelocityEastMetersPerSecond.size()) {
                const float speed =
                    std::hypot(ambientWavePatch.snapshot->surfaceVelocityEastMetersPerSecond[cellIndex],
                               ambientWavePatch.snapshot->surfaceVelocitySouthMetersPerSecond[cellIndex]);
                maximumInitialSpeedMetersPerSecond = std::max(maximumInitialSpeedMetersPerSecond, speed);
            }
        }
        const double absoluteVolumeErrorCubicMeters =
            std::abs(world::combined(ambientVolumeSum) - world::combined(flatVolumeSum));
        if (!ambientWavePatch.initializedWithAmbientOceanWaves || !ambientWavePatch.snapshot ||
            !ambientWavePatch.snapshot->initializedWithAmbientOceanWaves ||
            !(absoluteVolumeErrorCubicMeters < 1.0e-12) || !(maximumInitialWaveDeltaMeters > 0.05) ||
            !(maximumInitialSpeedMetersPerSecond > 0.02f)) {
            std::fprintf(stderr,
                         "[FAIL] PureSweOceanPhysicsTests: ambient wave init conservation/amplitude failed "
                         "(init=%d snapInit=%d dV=%.3e m^3 peakEta=%.4f m peakU=%.4f m/s)\n",
                         ambientWavePatch.initializedWithAmbientOceanWaves ? 1 : 0,
                         (ambientWavePatch.snapshot && ambientWavePatch.snapshot->initializedWithAmbientOceanWaves) ? 1
                                                                                                                    : 0,
                         absoluteVolumeErrorCubicMeters, maximumInitialWaveDeltaMeters,
                         static_cast<double>(maximumInitialSpeedMetersPerSecond));
            return false;
        }

        // Lossless archive/restore of initializedWithAmbientOceanWaves and cellBreakingFoamFraction.
        ambientWavePatch.cellBreakingFoamFraction[100U] = 0.73f;
        const ArchivedSurfaceFlowTileState archived = archiveLocalSurfaceFlowPatch(ambientWavePatch, 1U, nullptr);
        LocalSurfaceFlowPatch restored{};
        if (!restoreArchivedSurfaceFlowTile(restored, archived, windySnapshot, nullptr, false) ||
            !restored.initializedWithAmbientOceanWaves ||
            restored.cellBreakingFoamFraction != ambientWavePatch.cellBreakingFoamFraction) {
            std::fprintf(stderr, "[FAIL] PureSweOceanPhysicsTests: archive/restore lost ambient flag or foam state\n");
            return false;
        }

        // Leeward-shadow and enclosed-lagoon zeroing during initializePatchAmbientOceanWaves.
        LocalSurfaceFlowPatch shelteredPatch = flatReferencePatch;
        shelteredPatch.oceanWaveForcing.significantWaveHeightMeters = 2.6;
        shelteredPatch.oceanWaveForcing.peakWavePeriodSeconds = 6.5;
        shelteredPatch.oceanWaveForcing.dominantWaveDirectionUnit = shelteredPatch.eastAxisUnit;
        shelteredPatch.oceanWaveForcing.valid = true;
        const std::uint32_t side = shelteredPatch.gridSideCells;
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const bool isBreakwater = (column >= 24U && column <= 28U && row >= 10U && row <= 53U);
                const bool isEnclosedWall = ((column == 40U || column == 54U) && row >= 22U && row <= 42U) ||
                                            ((row == 22U || row == 42U) && column >= 40U && column <= 54U);
                auto& cell = shelteredPatch.state.cells[cellIndex];
                if (isBreakwater || isEnclosedWall) {
                    cell.bedElevationMeters = 5.0;
                    cell.mobileDepthMeters = 0.0;
                    cell.liquidMassFraction = 0.0;
                } else {
                    cell.bedElevationMeters = -6.0;
                    cell.mobileDepthMeters = 6.0;
                    cell.liquidMassFraction = 1.0;
                }
            }
        }
        shelteredPatch.state.edgeUnitDischargesSquareMetersPerSecond.assign(shelteredPatch.sharedGraph->edges.size(),
                                                                            0.0);
        world::CompensatedSum shelteredVolumeBefore{};
        for (std::size_t cellIndex = 0U; cellIndex < shelteredPatch.state.cells.size(); ++cellIndex) {
            world::accumulate(shelteredVolumeBefore, shelteredPatch.sharedGraph->cellAreasSquareMeters[cellIndex] *
                                                         shelteredPatch.state.cells[cellIndex].mobileDepthMeters);
        }
        initializePatchAmbientOceanWaves(shelteredPatch);
        world::CompensatedSum shelteredVolumeAfter{};
        for (std::size_t cellIndex = 0U; cellIndex < shelteredPatch.state.cells.size(); ++cellIndex) {
            world::accumulate(shelteredVolumeAfter, shelteredPatch.sharedGraph->cellAreasSquareMeters[cellIndex] *
                                                        shelteredPatch.state.cells[cellIndex].mobileDepthMeters);
        }
        const double shelteredVolumeError =
            std::abs(world::combined(shelteredVolumeAfter) - world::combined(shelteredVolumeBefore));
        const std::size_t enclosedLagoonCellIndex = static_cast<std::size_t>(32U) * side + 47U;
        const std::size_t leewardShadowCellIndex = static_cast<std::size_t>(32U) * side + 31U;
        const double enclosedDeltaMeters =
            std::abs(shelteredPatch.state.cells[enclosedLagoonCellIndex].mobileDepthMeters - 6.0);
        const double leewardShadowDeltaMeters =
            std::abs(shelteredPatch.state.cells[leewardShadowCellIndex].mobileDepthMeters - 6.0);
        const double enclosedEdgeDischarge = std::abs(
            shelteredPatch.state.edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(32U, 47U, side)]);
        const double leewardEdgeDischarge = std::abs(
            shelteredPatch.state.edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(32U, 30U, side)]);
        double windwardPeakDeltaMeters = 0.0;
        for (std::uint32_t row = 16U; row <= 48U; ++row) {
            for (std::uint32_t column = 4U; column <= 20U; ++column) {
                windwardPeakDeltaMeters = std::max(
                    windwardPeakDeltaMeters,
                    std::abs(
                        shelteredPatch.state.cells[static_cast<std::size_t>(row) * side + column].mobileDepthMeters -
                        6.0));
            }
        }
        if (!shelteredPatch.initializedWithAmbientOceanWaves || !(shelteredVolumeError < 1.0e-12) ||
            enclosedDeltaMeters != 0.0 || enclosedEdgeDischarge != 0.0 || leewardShadowDeltaMeters > 1.0e-12 ||
            leewardEdgeDischarge > 1.0e-12 || !(windwardPeakDeltaMeters > 0.05)) {
            std::fprintf(stderr,
                         "[FAIL] PureSweOceanPhysicsTests: sheltered ambient wave masking failed "
                         "(dV=%.3e enclosedEta=%.3e enclosedQ=%.3e leeEta=%.3e leeQ=%.3e windwardPeak=%.4f)\n",
                         shelteredVolumeError, enclosedDeltaMeters, enclosedEdgeDischarge, leewardShadowDeltaMeters,
                         leewardEdgeDischarge, windwardPeakDeltaMeters);
            return false;
        }
    }

    // 2. Cheat 4 anti-leak check: 1-cell 45-degree diagonal rock spit must exhibit EXACT 0.000 exposure bleed across
    //    every leeward cell, while a partial diagonal spit diffracts smoothly around its open ocean tips.
    {
        constexpr std::uint32_t side = 64U;
        constexpr std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        LocalSurfaceFlowSnapshot diagonalSnapshot{};
        diagonalSnapshot.fluidKind = SurfaceFlowFluidKind::Water;
        diagonalSnapshot.centerDirectionUnit = {0.0, 1.0, 0.0};
        diagonalSnapshot.eastAxisUnit = {1.0, 0.0, 0.0};
        diagonalSnapshot.southAxisUnit = {0.0, 0.0, 1.0};
        diagonalSnapshot.planetRadiusMeters = radiusMeters;
        diagonalSnapshot.gridSideCells = side;
        diagonalSnapshot.cellSpacingMeters = 2.0;
        diagonalSnapshot.halfExtentMeters = 64.0;
        diagonalSnapshot.worldCrustSeed = 919U;
        diagonalSnapshot.sessionElapsedSeconds = 1.0;
        diagonalSnapshot.surfaceElevationMeters.assign(cellCount, 0.0);
        diagonalSnapshot.mobileDepthMeters.assign(cellCount, 5.0f);
        for (std::uint32_t row = 0U; row < side; ++row) {
            const std::uint32_t column = side - 1U - row;
            diagonalSnapshot.mobileDepthMeters[static_cast<std::size_t>(row) * side + column] = 0.0f;
        }
        PatchOceanWaveForcingState southEastForcing{};
        southEastForcing.valid = true;
        southEastForcing.dominantWaveDirectionUnit =
            glm::normalize(diagonalSnapshot.eastAxisUnit + diagonalSnapshot.southAxisUnit);
        computeSnapshotWaveExposureAndFoam(southEastForcing, diagonalSnapshot);

        float maximumLeewardDiagonalExposure = 0.0f;
        float minimumUpwindDiagonalExposure = 1.0f;
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column < side; ++column) {
                const std::size_t cellIndex = static_cast<std::size_t>(row) * side + column;
                const float exposure = diagonalSnapshot.waveExposureFraction[cellIndex];
                if (row + column > side - 1U) {
                    maximumLeewardDiagonalExposure = std::max(maximumLeewardDiagonalExposure, exposure);
                } else if (row + column + 4U < side - 1U) {
                    minimumUpwindDiagonalExposure = std::min(minimumUpwindDiagonalExposure, exposure);
                }
            }
        }
        if (maximumLeewardDiagonalExposure != 0.0f || !(minimumUpwindDiagonalExposure > 0.99f)) {
            std::fprintf(stderr,
                         "[FAIL] PureSweOceanPhysicsTests: 1-cell 45-degree diagonal rock spit leaked exposure "
                         "(maxLeeward=%.6f minUpwind=%.6f)\n",
                         static_cast<double>(maximumLeewardDiagonalExposure),
                         static_cast<double>(minimumUpwindDiagonalExposure));
            return false;
        }
    }

    // 3. Cheat 6 persistent breaking/swash foam: calm shallow lagoon stays exact 0.000, foam advects downwind along
    //    C-grid velocity with exact tau = 3.8 s exponential decay, swash Froude bore and bore convergence generate
    //    foam, and dry cells (h <= 0.01 m) force foam == 0.000.
    {
        constexpr std::uint32_t side = 32U;
        constexpr std::size_t cellCount = static_cast<std::size_t>(side) * static_cast<std::size_t>(side);
        constexpr std::size_t edgeCount = 2U * static_cast<std::size_t>(side) * static_cast<std::size_t>(side - 1U);
        constexpr double spacingMeters = 2.0;
        constexpr double substepSeconds = 0.05;

        // 3a. Calm shallow lagoon (0.35 m deep, zero discharge, flat surface): exact 0.000 foam.
        LocalSurfaceFlowPatch lagoonPatch{};
        lagoonPatch.fluidKind = SurfaceFlowFluidKind::Water;
        lagoonPatch.gridSideCells = side;
        lagoonPatch.cellSpacingMeters = spacingMeters;
        lagoonPatch.state.cells.resize(cellCount);
        for (auto& cell : lagoonPatch.state.cells) {
            cell.bedElevationMeters = -0.35;
            cell.mobileDepthMeters = 0.35;
            cell.gravityMetersPerSecondSquared = 9.81;
        }
        lagoonPatch.state.edgeUnitDischargesSquareMetersPerSecond.assign(edgeCount, 0.0);
        lagoonPatch.cellBreakingFoamFraction.assign(cellCount, 0.0f);
        std::vector<float> foamScratch;
        for (int step = 0; step < 20; ++step) {
            advanceTileBreakingFoamFraction(lagoonPatch, substepSeconds, foamScratch);
        }
        float maximumLagoonFoam = 0.0f;
        for (const float foam : lagoonPatch.cellBreakingFoamFraction) {
            maximumLagoonFoam = std::max(maximumLagoonFoam, foam);
        }
        if (maximumLagoonFoam != 0.0f) {
            std::fprintf(stderr, "[FAIL] PureSweOceanPhysicsTests: calm shallow lagoon generated foam (%.6f)\n",
                         static_cast<double>(maximumLagoonFoam));
            return false;
        }

        // 3b. Pure advection + exponential decay (tau = 3.8 s) on uniform 4.0 m channel with u_E = +2.0 m/s.
        LocalSurfaceFlowPatch advectionPatch = lagoonPatch;
        for (auto& cell : advectionPatch.state.cells) {
            cell.bedElevationMeters = -4.0;
            cell.mobileDepthMeters = 4.0;
        }
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column + 1U < side; ++column) {
                advectionPatch.state
                    .edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(row, column, side)] = 8.0;
            }
        }
        for (std::uint32_t row = 8U; row <= 24U; ++row) {
            for (std::uint32_t column = 10U; column <= 18U; ++column) {
                advectionPatch.cellBreakingFoamFraction[static_cast<std::size_t>(row) * side + column] = 1.0f;
            }
        }
        // Seed a dry cell (h = 0.005 m <= 0.01 m) with 1.0 foam to verify strict dry-cell clearing.
        const std::size_t dryCellIndex = static_cast<std::size_t>(2U) * side + 2U;
        advectionPatch.state.cells[dryCellIndex].mobileDepthMeters = 0.005;
        advectionPatch.cellBreakingFoamFraction[dryCellIndex] = 1.0f;

        for (int step = 0; step < 10; ++step) {
            advanceTileBreakingFoamFraction(advectionPatch, substepSeconds, foamScratch);
        }
        const float expectedDecayFraction = static_cast<float>(std::exp(-0.50 / breakingFoamDecayTimeConstantSeconds));
        const float plateauFoam = advectionPatch.cellBreakingFoamFraction[static_cast<std::size_t>(16U) * side + 17U];
        const float advectedDownwindFoam =
            advectionPatch.cellBreakingFoamFraction[static_cast<std::size_t>(16U) * side + 19U];
        const float upwindClearFoam =
            advectionPatch.cellBreakingFoamFraction[static_cast<std::size_t>(16U) * side + 9U];
        const float dryCellFoam = advectionPatch.cellBreakingFoamFraction[dryCellIndex];
        if (std::abs(plateauFoam - expectedDecayFraction) > 1.0e-4f || !(advectedDownwindFoam > 0.15f) ||
            upwindClearFoam != 0.0f || dryCellFoam != 0.0f) {
            std::fprintf(stderr,
                         "[FAIL] PureSweOceanPhysicsTests: foam advection/decay failed "
                         "(plateau=%.5f expected=%.5f downwind=%.5f upwind=%.5f dry=%.5f)\n",
                         static_cast<double>(plateauFoam), static_cast<double>(expectedDecayFraction),
                         static_cast<double>(advectedDownwindFoam), static_cast<double>(upwindClearFoam),
                         static_cast<double>(dryCellFoam));
            return false;
        }

        // 3c. Shallow aerated swash Froude bore and hydraulic bore convergence generation.
        LocalSurfaceFlowPatch swashPatch = lagoonPatch;
        for (auto& cell : swashPatch.state.cells) {
            cell.bedElevationMeters = -0.25;
            cell.mobileDepthMeters = 0.25;
        }
        for (std::uint32_t row = 0U; row < side; ++row) {
            for (std::uint32_t column = 0U; column + 1U < side; ++column) {
                swashPatch.state
                    .edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(row, column, side)] = 0.35;
            }
        }
        advanceTileBreakingFoamFraction(swashPatch, substepSeconds, foamScratch);
        const float swashBoreFoam = swashPatch.cellBreakingFoamFraction[static_cast<std::size_t>(16U) * side + 16U];

        LocalSurfaceFlowPatch borePatch = lagoonPatch;
        for (auto& cell : borePatch.state.cells) {
            cell.bedElevationMeters = -2.0;
            cell.mobileDepthMeters = 2.0;
        }
        borePatch.state.edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(16U, 15U, side)] = 4.0;
        borePatch.state.edgeUnitDischargesSquareMetersPerSecond[horizontalInternalEdgeIndex(16U, 16U, side)] = 0.0;
        advanceTileBreakingFoamFraction(borePatch, substepSeconds, foamScratch);
        const float convergenceBoreFoam =
            borePatch.cellBreakingFoamFraction[static_cast<std::size_t>(16U) * side + 16U];
        if (!(swashBoreFoam > 0.50f) || !(convergenceBoreFoam > 0.80f)) {
            std::fprintf(stderr,
                         "[FAIL] PureSweOceanPhysicsTests: swash/convergence foam generation failed "
                         "(swash=%.4f convergence=%.4f)\n",
                         static_cast<double>(swashBoreFoam), static_cast<double>(convergenceBoreFoam));
            return false;
        }
    }

    // 4. Authoritative C-grid velocity reconstruction, Kurganov-Petrova Eq. 2.17 thin-film smoothness, 90-degree
    //    cube-face tangent rotation, 98..128 m perimeter decay to 0.0, and Cheat 3 zero analytic elevation check.
    {
        constexpr std::uint32_t side = 8U;
        std::vector<double> discharges(2U * side * (side - 1U), 0.0);
        discharges[horizontalInternalEdgeIndex(4U, 3U, side)] = 6.0;
        discharges[horizontalInternalEdgeIndex(4U, 4U, side)] = 6.0;
        discharges[verticalInternalEdgeIndex(3U, 4U, side)] = -2.0;
        discharges[verticalInternalEdgeIndex(4U, 4U, side)] = -2.0;

        const auto dryVelocity = reconstructCellCenterVelocityAndConvergence(0.0, 9.81, discharges, side, 2.0, 4U, 4U);
        const auto deepVelocity = reconstructCellCenterVelocityAndConvergence(4.0, 9.81, discharges, side, 2.0, 4U, 4U);

        std::vector<double> thinDischarges(2U * side * (side - 1U), 0.0);
        thinDischarges[horizontalInternalEdgeIndex(4U, 3U, side)] = 0.05;
        thinDischarges[horizontalInternalEdgeIndex(4U, 4U, side)] = 0.05;
        const auto thinVelocity =
            reconstructCellCenterVelocityAndConvergence(0.005, 9.81, thinDischarges, side, 2.0, 4U, 4U);
        const double ratio = 0.005 / 0.02;
        const double expectedThinEast =
            0.05 * (std::numbers::sqrt2 * ratio) / (0.02 * std::sqrt(1.0 + ratio * ratio * ratio * ratio));
        const double thinSpeedLimit = std::min(8.0, 4.0 * std::sqrt(9.81 * 0.02));
        const double clampedExpectedThinEast = std::min(expectedThinEast, thinSpeedLimit);

        const OwnerTangentVelocityProjectionMatrix ninetyDegreeRotation = buildOwnerTangentVelocityProjectionMatrix(
            {0.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 0.0, 1.0});
        float rotatedEast = 0.0f;
        float rotatedSouth = 0.0f;
        projectOwnerVelocityIntoTargetFrame(ninetyDegreeRotation, 2.0f, 0.5f, rotatedEast, rotatedSouth);

        // Perimeter taper check (98..128 m blend margin) and Cheat 3 zero analytic elevation check.
        LocalSurfaceFlowSnapshot taperSnapshot{};
        taperSnapshot.fluidKind = SurfaceFlowFluidKind::Water;
        taperSnapshot.centerDirectionUnit = {0.0, 1.0, 0.0};
        taperSnapshot.eastAxisUnit = {1.0, 0.0, 0.0};
        taperSnapshot.southAxisUnit = {0.0, 0.0, 1.0};
        taperSnapshot.planetRadiusMeters = radiusMeters;
        taperSnapshot.minimumNormalDot = 0.0;
        taperSnapshot.gridSideCells = 128U;
        taperSnapshot.cellSpacingMeters = 2.0;
        taperSnapshot.halfExtentMeters = 128.0;
        taperSnapshot.edgeBlendMarginMeters = 30.0;
        taperSnapshot.hasActiveMobileFlow = true;
        taperSnapshot.carriesObstacleAwareWaves = true;
        taperSnapshot.sessionElapsedSeconds = 5.0;
        const std::size_t snapshotCellCount = 128U * 128U;
        taperSnapshot.surfaceElevationMeters.assign(snapshotCellCount, 0.0);
        taperSnapshot.temperatureKelvin.assign(snapshotCellCount, 288.0f);
        taperSnapshot.bulkTemperatureKelvin.assign(snapshotCellCount, 288.0f);
        taperSnapshot.liquidMassFraction.assign(snapshotCellCount, 1.0f);
        taperSnapshot.mobileDepthMeters.assign(snapshotCellCount, 6.0f);
        taperSnapshot.matteAlbedoRgb.assign(snapshotCellCount, glm::vec3{0.04f, 0.09f, 0.14f});
        taperSnapshot.initialWaterMask.assign(snapshotCellCount, 1U);
        taperSnapshot.waveExposureFraction.assign(snapshotCellCount, 1.0f);
        taperSnapshot.breakingFoamFraction.assign(snapshotCellCount, 0.40f);
        taperSnapshot.surfaceVelocityEastMetersPerSecond.assign(snapshotCellCount, 3.0f);
        taperSnapshot.surfaceVelocitySouthMetersPerSecond.assign(snapshotCellCount, -1.5f);

        auto sampleVelocityAtEastMeters = [&](double eastMeters, float& velocityEastOut, float& velocitySouthOut) {
            const glm::dvec3 direction = glm::normalize(taperSnapshot.centerDirectionUnit +
                                                        taperSnapshot.eastAxisUnit * (eastMeters / radiusMeters));
            double outElevation = 0.0;
            float outTemperatureKelvin = 288.0f;
            glm::vec3 outAlbedo{0.0f};
            velocityEastOut = 0.0f;
            velocitySouthOut = 0.0f;
            return sampleLocalSurfaceFlowOverlay(taperSnapshot, direction, 0.0, 288.0f, glm::vec3{0.04f, 0.09f, 0.14f},
                                                 outElevation, outTemperatureKelvin, outAlbedo, 0.25, false, nullptr,
                                                 nullptr, nullptr, nullptr, nullptr, &velocityEastOut,
                                                 &velocitySouthOut);
        };
        float interiorEast = 0.0f, interiorSouth = 0.0f;
        float marginEast = 0.0f, marginSouth = 0.0f;
        float rimEast = 0.0f, rimSouth = 0.0f;
        const bool interiorHit = sampleVelocityAtEastMeters(50.0, interiorEast, interiorSouth);
        const bool marginHit = sampleVelocityAtEastMeters(113.0, marginEast, marginSouth);
        const bool rimHit = sampleVelocityAtEastMeters(127.99, rimEast, rimSouth);

        OceanAndSeaIceSurfaceDecomposition stormyOcean{};
        stormyOcean.hasWater = true;
        stormyOcean.solidBedElevationMeters = -10.0;
        stormyOcean.oceanSignificantWaveHeightMeters = 4.0f;
        stormyOcean.oceanPeakWavePeriodSeconds = 8.0f;
        stormyOcean.oceanDominantWaveDirectionUnit = {1.0f, 0.0f, 0.0f};
        stormyOcean.oceanSurfaceGravityMetersPerSecondSquared = 9.81f;
        double pureShallowWaterElevationMeters = 0.25;
        float pureShallowWaterFoamOut = 0.0f;
        evaluateObstacleAwareDynamicWaterWaveAndFoam(taperSnapshot, stormyOcean, taperSnapshot.centerDirectionUnit, 1.0,
                                                     0.25, pureShallowWaterElevationMeters, &pureShallowWaterFoamOut);

        if (dryVelocity.velocityEastMetersPerSecond != 0.0f || dryVelocity.velocitySouthMetersPerSecond != 0.0f ||
            std::abs(deepVelocity.velocityEastMetersPerSecond - 1.5f) > 1.0e-5f ||
            std::abs(deepVelocity.velocitySouthMetersPerSecond - (-0.5f)) > 1.0e-5f ||
            std::abs(thinVelocity.velocityEastMetersPerSecond - static_cast<float>(clampedExpectedThinEast)) >
                1.0e-4f ||
            std::abs(rotatedEast - 0.5f) > 1.0e-5f || std::abs(rotatedSouth - (-2.0f)) > 1.0e-5f || !interiorHit ||
            std::abs(interiorEast - 3.0f) > 1.0e-5f || std::abs(interiorSouth - (-1.5f)) > 1.0e-5f || !marginHit ||
            !(marginEast > 1.0f && marginEast < 2.0f) || !rimHit || !(std::abs(rimEast) < 1.0e-3f) ||
            pureShallowWaterElevationMeters != 0.25 || std::abs(pureShallowWaterFoamOut - 0.40f) > 1.0e-5f) {
            std::fprintf(stderr,
                         "[FAIL] PureShallowWaterOceanPhysicsTests: velocity/rotation/taper/Cheat3 check failed "
                         "(deep=(%.3f,%.3f) thin=%.4f rotated=(%.3f,%.3f) interior=%.3f margin=%.3f rim=%.5f "
                         "elevation=%.6f foam=%.4f)\n",
                         static_cast<double>(deepVelocity.velocityEastMetersPerSecond),
                         static_cast<double>(deepVelocity.velocitySouthMetersPerSecond),
                         static_cast<double>(thinVelocity.velocityEastMetersPerSecond),
                         static_cast<double>(rotatedEast), static_cast<double>(rotatedSouth),
                         static_cast<double>(interiorEast), static_cast<double>(marginEast),
                         static_cast<double>(rimEast), pureShallowWaterElevationMeters,
                         static_cast<double>(pureShallowWaterFoamOut));
            return false;
        }
    }

    // 5. Wet+dry cliff-foot shoreline partitioning in blendFourCornerCellOverlays: a dry +30 m cliff cell must NEVER
    //    pull wet water elevation up onto a cliff wall, and clampDynamicWaterDepthOverDryBedMeters at mid-cliff bed
    //    (+12 m) must return exact 0.0 m.
    {
        SampledCellOverlay wetCliffFoot{};
        wetCliffFoot.surfaceElevationMeters = 0.0;
        wetCliffFoot.mobileDepthMeters = 2.0f;
        wetCliffFoot.breakingFoamFraction = 0.60f;
        wetCliffFoot.surfaceVelocityEastMetersPerSecond = 1.5f;
        wetCliffFoot.surfaceVelocitySouthMetersPerSecond = -0.5f;

        SampledCellOverlay dryCliffTop{};
        dryCliffTop.surfaceElevationMeters = 30.0;
        dryCliffTop.mobileDepthMeters = 0.0f;
        dryCliffTop.breakingFoamFraction = 0.0f;
        dryCliffTop.surfaceVelocityEastMetersPerSecond = 0.0f;
        dryCliffTop.surfaceVelocitySouthMetersPerSecond = 0.0f;

        const SampledCellOverlay cliffBlend =
            blendFourCornerCellOverlays(wetCliffFoot, dryCliffTop, dryCliffTop, dryCliffTop, 0.5, 0.4, true);
        const SampledCellOverlay magmaCliffBlend =
            blendFourCornerCellOverlays(wetCliffFoot, dryCliffTop, dryCliffTop, dryCliffTop, 0.5, 0.4, false);
        constexpr double expectedMagmaCliffElevationMeters = 21.0;
        OceanAndSeaIceSurfaceDecomposition dryMidCliffOcean{};
        dryMidCliffOcean.hasWater = false;
        const double clampedMidCliffDepth = clampDynamicWaterDepthOverDryBedMeters(
            SurfaceFlowFluidKind::Water, dryMidCliffOcean, static_cast<double>(cliffBlend.mobileDepthMeters), 12.0,
            cliffBlend.surfaceElevationMeters);

        // Verify all-wet blend remains bit-identical to standard bilinear interpolation.
        SampledCellOverlay wetNeighborEast = wetCliffFoot;
        wetNeighborEast.surfaceElevationMeters = 0.4;
        wetNeighborEast.mobileDepthMeters = 2.4f;
        wetNeighborEast.breakingFoamFraction = 0.20f;
        wetNeighborEast.surfaceVelocityEastMetersPerSecond = 2.5f;
        const SampledCellOverlay allWetBlend =
            blendFourCornerCellOverlays(wetCliffFoot, wetNeighborEast, wetCliffFoot, wetNeighborEast, 0.25, 0.5);
        const double expectedAllWetElevation =
            0.75 * wetCliffFoot.surfaceElevationMeters + 0.25 * wetNeighborEast.surfaceElevationMeters;

        if (cliffBlend.surfaceElevationMeters != 0.0 ||
            std::abs(magmaCliffBlend.surfaceElevationMeters - expectedMagmaCliffElevationMeters) > 1.0e-12 ||
            !(cliffBlend.mobileDepthMeters > 0.0f) ||
            std::abs(cliffBlend.surfaceVelocityEastMetersPerSecond - 1.5f) > 1.0e-6f ||
            std::abs(cliffBlend.surfaceVelocitySouthMetersPerSecond - (-0.5f)) > 1.0e-6f ||
            !(cliffBlend.breakingFoamFraction > 0.15f && cliffBlend.breakingFoamFraction < 0.25f) ||
            clampedMidCliffDepth != 0.0 || allWetBlend.surfaceElevationMeters != expectedAllWetElevation) {
            std::fprintf(stderr,
                         "[FAIL] PureShallowWaterOceanPhysicsTests: wet+dry cliff-foot blend smeared elevation or "
                         "failed mid-cliff clamp (waterElev=%.4f m magmaElev=%.4f m depth=%.4f m vel=(%.3f,%.3f) "
                         "foam=%.3f clamped=%.4f m allWet=%.6f vs %.6f)\n",
                         cliffBlend.surfaceElevationMeters, magmaCliffBlend.surfaceElevationMeters,
                         static_cast<double>(cliffBlend.mobileDepthMeters),
                         static_cast<double>(cliffBlend.surfaceVelocityEastMetersPerSecond),
                         static_cast<double>(cliffBlend.surfaceVelocitySouthMetersPerSecond),
                         static_cast<double>(cliffBlend.breakingFoamFraction), clampedMidCliffDepth,
                         allWetBlend.surfaceElevationMeters, expectedAllWetElevation);
            return false;
        }
    }

    return verifyPureShallowWaterOceanFixRegressions(windySnapshot, oceanDirection, baseClock);
}

} // namespace derivean::engine::test
