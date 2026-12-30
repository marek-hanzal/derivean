#pragma once

#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "terrain-archetypes/ClusteredPowerLawClutterChecks.hpp"
#include "terrain-archetypes/FlagshipVolumeStackArchetypeChecks.hpp"
#include "terrain-archetypes/GeologicalVolumeStackRegressionChecks.hpp"
#include "terrain-archetypes/GeologicalVolumeStackSeamChecks.hpp"
#include "terrain-archetypes/GeologicalVolumeStackSurfaceChecks.hpp"
#include "terrain-archetypes/GeologicalVolumeStackTestHelpers.hpp"
#include "terrain-archetypes/GeologicalVolumeStackWiringChecks.hpp"
#include "terrain-archetypes/RemainingVolumeStackArchetypeChecks.hpp"
#include "terrain-archetypes/TerrainArchetypeLayeredCompositionChecks.hpp"
#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyVolumeStackParallelDeterminismAndBrickTiming(
    const simulation::planetColumns::PlanetColumns& planetColumns, core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;
    constexpr std::size_t gridPerSide = 19U;
    constexpr std::size_t totalNodes = gridPerSide * gridPerSide * gridPerSide;

    simulation::planetColumns::PlanetColumns multiHorizonColumns = planetColumns;
    simulation::columnStratigraphy::ensureStratigraphySlotCapacity(multiHorizonColumns.stratigraphy, 3U);
    if (multiHorizonColumns.stratigraphy.activeUnitCount.size() > 0U) {
        simulation::columnStratigraphy::StratigraphicHorizonUnit basalUnit{};
        basalUnit.maficSilicateMassPerAreaKilogramsPerSquareMeter = 3.0e6;
        basalUnit.cementationFraction = 1.0F;
        simulation::columnStratigraphy::StratigraphicHorizonUnit shaleUnit{};
        shaleUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter = 2.0e4;
        shaleUnit.fineClasticMassPerAreaKilogramsPerSquareMeter = 2.0e4;
        shaleUnit.porosityFraction = 0.25F;
        shaleUnit.cementationFraction = 0.40F;
        simulation::columnStratigraphy::StratigraphicHorizonUnit capUnit{};
        capUnit.felsicSilicateMassPerAreaKilogramsPerSquareMeter = 1.6e4;
        capUnit.coarseClasticMassPerAreaKilogramsPerSquareMeter = 1.6e4;
        capUnit.porosityFraction = 0.12F;
        capUnit.cementationFraction = 0.92F;
        simulation::columnStratigraphy::writeStratigraphicHorizonUnit(multiHorizonColumns.stratigraphy, 0U, 0U,
                                                                      basalUnit);
        simulation::columnStratigraphy::writeStratigraphicHorizonUnit(multiHorizonColumns.stratigraphy, 0U, 1U,
                                                                      shaleUnit);
        simulation::columnStratigraphy::writeStratigraphicHorizonUnit(multiHorizonColumns.stratigraphy, 0U, 2U,
                                                                      capUnit);
        multiHorizonColumns.stratigraphy.activeUnitCount[0U] = 3U;
    }

    const OwnedGeologicalColumnStack ownedColumn =
        prepareGeologicalColumnStackFromPlanetColumn(multiHorizonColumns, 0U);
    const PreparedGeologicalColumnStack& preparedColumn = ownedColumn.columnStack;
    const GeologicalStackRecipe recipe = foldedThrustBedrockRecipe;
    const ArchetypeLodContext lodContext{};
    const core::Vector3Double cliffNormal =
        core::normalizeVector(core::addVectors(preparedColumn.radialUpUnit, preparedColumn.dipAxisUnit));

    const auto evaluateNode = [&](std::size_t linearIndex) noexcept -> GeologicalFieldSample {
        const std::size_t indexX = linearIndex % gridPerSide;
        const std::size_t indexY = (linearIndex / gridPerSide) % gridPerSide;
        const std::size_t indexZ = linearIndex / (gridPerSide * gridPerSide);
        const double strikeMeters = (static_cast<double>(indexX) - 9.0) * 0.5;
        const double elevationOffsetMeters = (static_cast<double>(indexY) - 9.0) * 0.5;
        const double dipMeters = (static_cast<double>(indexZ) - 9.0) * 0.5;
        const core::Vector3Double positionMeters =
            makeColumnLocalWorldPosition(preparedColumn, strikeMeters, elevationOffsetMeters, dipMeters);
        const double baseSignedDistanceMeters = 0.7071067811865475 * (elevationOffsetMeters + dipMeters);
        return evaluateGeologicalVolumeStack3D(positionMeters, baseSignedDistanceMeters, cliffNormal, preparedColumn,
                                               recipe, lodContext);
    };

    std::vector<GeologicalFieldSample> singleThreadSamples(totalNodes);
    const auto singleStart = std::chrono::steady_clock::now();
    for (std::size_t linearIndex = 0U; linearIndex < totalNodes; ++linearIndex) {
        singleThreadSamples[linearIndex] = evaluateNode(linearIndex);
    }
    const auto singleEnd = std::chrono::steady_clock::now();

    std::vector<GeologicalFieldSample> fourThreadSamples(totalNodes);
    const auto parallelStart = std::chrono::steady_clock::now();
    fourThreadQueue.runBatch(totalNodes, [&](std::size_t linearIndex) {
        fourThreadSamples[linearIndex] = evaluateNode(linearIndex);
    });
    const auto parallelEnd = std::chrono::steady_clock::now();

    const double singleMilliseconds = std::chrono::duration<double, std::milli>(singleEnd - singleStart).count();
    const double parallelMilliseconds = std::chrono::duration<double, std::milli>(parallelEnd - parallelStart).count();
    std::fprintf(
        stdout, "[INFO] GeologicalVolumeStack 19^3 brick (6,859 nodes): 1T=%.3f ms, 4T=%.3f ms (horizons=%u)\n",
        singleMilliseconds, parallelMilliseconds, static_cast<unsigned>(ownedColumn.horizonProfile.horizonCount));

    for (std::size_t linearIndex = 0U; linearIndex < totalNodes; ++linearIndex) {
        if (!areGeologicalFieldSamplesBitwiseEqual(singleThreadSamples[linearIndex], fourThreadSamples[linearIndex]) ||
            !isGeologicalFieldSampleFiniteAndBounded(singleThreadSamples[linearIndex])) {
            std::fprintf(stderr, "[FAIL] GeologicalVolumeStack: 1T != 4T or invalid sample at node %zu\n", linearIndex);
            return false;
        }
    }
    return ownedColumn.horizonProfile.horizonCount == 3U &&
           ownedColumn.horizonProfile.horizons[0U].hardness > ownedColumn.horizonProfile.horizons[1U].hardness;
}

[[nodiscard]] inline bool verifyVolumeStackTrueThreeDimensionalOverhang() {
    using namespace terrainArchetypes;
    const OwnedGeologicalColumnStack column = makeStratifiedOverhangColumnFixture();
    GeologicalStackRecipe recipe = stratifiedEscarpmentRecipe;
    recipe.beddingTiltDegrees = 0.0;
    recipe.foldAmplitudeMeters = 0.0;
    recipe.faultSpacingMeters = 0.0;
    recipe.conjugateJointSetCount = 0U;
    recipe.talusDepositThicknessMeters = 0.0;
    recipe.soilMantleCapThicknessMeters = 0.0;
    recipe.snowAccumulationThicknessMeters = 0.0;

    const core::Vector3Double cliffNormal = core::normalizeVector(core::Vector3Double{1.0, 1.0, 0.0});
    const ArchetypeLodContext fineLevelOfDetail{};
    const double macroSurfaceOffsetAtColumnMeters = -5.5;

    bool sawBasalSolid = false;
    bool sawUndercutAir = false;
    bool sawOverhangSolid = false;
    bool sawOpenSky = false;
    for (int stepIndex = -64; stepIndex <= 24; ++stepIndex) {
        const double elevationOffsetMeters = static_cast<double>(stepIndex) * 0.25;
        const double baseSignedDistanceMeters =
            0.7071067811865475 * (elevationOffsetMeters - macroSurfaceOffsetAtColumnMeters);
        const core::Vector3Double queryPosition = makeColumnLocalWorldPosition(column, 0.0, elevationOffsetMeters, 0.0);
        const GeologicalFieldSample sample = evaluateGeologicalVolumeStack3D(
            queryPosition, baseSignedDistanceMeters, cliffNormal, column, recipe, fineLevelOfDetail);
        if (!sawBasalSolid && sample.signedDistanceMeters < -0.25) {
            sawBasalSolid = true;
        } else if (sawBasalSolid && !sawUndercutAir && sample.signedDistanceMeters > 0.25) {
            sawUndercutAir = true;
        } else if (sawUndercutAir && !sawOverhangSolid && sample.signedDistanceMeters < -0.25) {
            sawOverhangSolid = true;
        } else if (sawOverhangSolid && sample.signedDistanceMeters > 0.25) {
            sawOpenSky = true;
        }
    }

    if (!sawBasalSolid || !sawUndercutAir || !sawOverhangSolid || !sawOpenSky) {
        std::fprintf(stderr,
                     "[FAIL] GeologicalVolumeStack: Pass 3 multi-valued overhang proof failed "
                     "(basal=%d undercut=%d overhang=%d sky=%d)\n",
                     sawBasalSolid ? 1 : 0, sawUndercutAir ? 1 : 0, sawOverhangSolid ? 1 : 0, sawOpenSky ? 1 : 0);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyVolumeStackFaultThrowAndFolding() {
    using namespace terrainArchetypes;
    const OwnedGeologicalColumnStack column = makeStratifiedOverhangColumnFixture();

    GeologicalStackRecipe flatRecipe{};
    flatRecipe.beddingTiltDegrees = 0.0;
    flatRecipe.foldAmplitudeMeters = 0.0;
    flatRecipe.faultSpacingMeters = 0.0;
    const StratigraphicWarpSample flatAtZero =
        warpStratigraphicSpace3D(makeColumnLocalWorldPosition(column, 0.0, 0.0, 0.0), column, flatRecipe);
    const StratigraphicWarpSample flatAtTen =
        warpStratigraphicSpace3D(makeColumnLocalWorldPosition(column, 0.0, 0.0, 10.0), column, flatRecipe);
    if (std::abs(flatAtTen.stratigraphicHeightMeters - flatAtZero.stratigraphicHeightMeters) > 1.0e-3) {
        std::fprintf(stderr, "[FAIL] GeologicalVolumeStack: flat undeformed stratigraphic height drifted laterally\n");
        return false;
    }

    GeologicalStackRecipe deformedRecipe = foldedThrustBedrockRecipe;
    deformedRecipe.beddingTiltDegrees = 25.0;
    deformedRecipe.foldAmplitudeMeters = 14.0;
    deformedRecipe.foldWavelengthMeters = 80.0;
    deformedRecipe.foldAsymmetryFactor = 0.55;
    deformedRecipe.faultSpacingMeters = 40.0;
    deformedRecipe.faultDipDegrees = 35.0;
    deformedRecipe.faultThrowMeters = 18.0;

    double maximumLateralSlope = 0.0;
    double maximumFaultJumpMeters = 0.0;
    double previousHeightMeters = 0.0;
    for (int sampleIndex = 0; sampleIndex <= 800; ++sampleIndex) {
        const double dipMeters = static_cast<double>(sampleIndex) * 0.1;
        const StratigraphicWarpSample sample =
            warpStratigraphicSpace3D(makeColumnLocalWorldPosition(column, 0.0, 0.0, dipMeters), column, deformedRecipe);
        if (sampleIndex > 0) {
            const double deltaHeight = std::abs(sample.stratigraphicHeightMeters - previousHeightMeters);
            if (deltaHeight > 5.0) {
                maximumFaultJumpMeters = std::max(maximumFaultJumpMeters, deltaHeight);
            } else {
                maximumLateralSlope = std::max(maximumLateralSlope, deltaHeight / 0.1);
            }
        }
        previousHeightMeters = sample.stratigraphicHeightMeters;
    }

    const bool valid = maximumLateralSlope > 0.65 && std::abs(maximumFaultJumpMeters - 18.0) < 1.5;
    if (!valid) {
        std::fprintf(
            stderr,
            "[FAIL] GeologicalVolumeStack: Pass 1 fold/fault proof failed (maximumSlope=%.3f, maximumJump=%.3f m)\n",
            maximumLateralSlope, maximumFaultJumpMeters);
    }
    return valid;
}

[[nodiscard]] inline bool verifyGeologicalVolumeStack(const simulation::planetColumns::PlanetColumns& planetColumns,
                                                      core::WorkQueue& fourThreadQueue) {
    return verifyVolumeStackParallelDeterminismAndBrickTiming(planetColumns, fourThreadQueue) &&
           verifyVolumeStackTrueThreeDimensionalOverhang() && verifyVolumeStackFaultThrowAndFolding() &&
           verifyVolumeStackBrittleConjugateFractures() && verifyVolumeStackSurficialMantleAndNyquistLod() &&
           verifyMultiScaleDomainWarpAndAnisotropy(fourThreadQueue) &&
           verifyVolumeStackBandABSeamParity(fourThreadQueue) &&
           verifyFlagshipArchetypeVolumeStackMigration(fourThreadQueue) &&
           verifyRemainingArchetypesVolumeStackMigration(fourThreadQueue) &&
           verifyGeologicalVolumeStackP0Regressions() && verifyClusteredPowerLawClutterAndShelteredGrass() &&
           verifyTerrainArchetypeLayeredCompositionAndBandBTiming(planetColumns, fourThreadQueue);
}

} // namespace derivean::engine::test::detail
