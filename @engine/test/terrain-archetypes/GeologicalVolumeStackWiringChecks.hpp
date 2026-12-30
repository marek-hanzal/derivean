#pragma once

#include "terrain-archetypes/GeologicalVolumeStackTestHelpers.hpp"
#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "terrain-archetypes/fn/PrepareGeologicalColumnStack.hpp"
#include "terrain-archetypes/fn/WarpStratigraphicSpace3D.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyMultiScaleDomainWarpAndAnisotropy(core::WorkQueue& fourThreadQueue) {
    using namespace terrainArchetypes;

    // 1. Multi-scale 3-octave domain warping breaks periodic fold repetition and stays strictly Nyquist-gated.
    WorldArchetypeContext anisotropicContext{};
    anisotropicContext.unitDirection = core::normalizeVector(core::Vector3Double{0.35, 0.85, 0.39});
    anisotropicContext.planetRadiusMeters = defaultPlanetRadiusMeters;
    anisotropicContext.elevationMeters = 240.0;
    anisotropicContext.solidSeabedElevationMeters = 240.0;
    anisotropicContext.worldPositionMeters =
        core::scaleVector(anisotropicContext.unitDirection, defaultPlanetRadiusMeters + 240.0);
    anisotropicContext.tectonicStrikeWorldUnit = core::Vector3Double{0.80, -0.35, 0.48};
    anisotropicContext.lithosphereFabricStrength = 0.90;
    anisotropicContext.prevailingWindWorldVectorMetersPerSecond = core::Vector3Double{12.0, 0.0, 4.0};
    anisotropicContext.coarseSiliciclasticThicknessMeters = 18.0;
    anisotropicContext.fineSiliciclasticThicknessMeters = 24.0;
    anisotropicContext.sedimentLithificationFraction = 0.85;
    anisotropicContext.snowMassKilogramsPerSquareMeter = 360.0;
    anisotropicContext.surfaceTemperatureKelvin = 262.0;
    anisotropicContext.localSlopeGradient = 1.1;
    anisotropicContext.brittleDamage = 0.65;
    anisotropicContext.planetSeed = 6012026ULL;

    const OwnedGeologicalColumnStack strongAnisotropyOwned = prepareGeologicalColumnStack(anisotropicContext);
    const PreparedGeologicalColumnStack& strongAnisotropyColumn = strongAnisotropyOwned.columnStack;
    WorldArchetypeContext calmIsotropicContext = anisotropicContext;
    calmIsotropicContext.lithosphereFabricStrength = 0.0;
    calmIsotropicContext.prevailingWindWorldVectorMetersPerSecond = core::Vector3Double{0.0, 0.0, 0.0};
    const OwnedGeologicalColumnStack calmIsotropicOwned = prepareGeologicalColumnStack(calmIsotropicContext);
    const PreparedGeologicalColumnStack& calmIsotropicColumn = calmIsotropicOwned.columnStack;

    WorldArchetypeContext reversedWindContext = anisotropicContext;
    reversedWindContext.prevailingWindWorldVectorMetersPerSecond = core::Vector3Double{-12.0, 0.0, -4.0};
    const OwnedGeologicalColumnStack reversedWindOwned = prepareGeologicalColumnStack(reversedWindContext);
    const PreparedGeologicalColumnStack& reversedWindColumn = reversedWindOwned.columnStack;

    GeologicalStackRecipe nonPeriodicFoldRecipe = foldedThrustBedrockRecipe;
    nonPeriodicFoldRecipe.beddingTiltDegrees = 0.0;
    nonPeriodicFoldRecipe.faultSpacingMeters = 0.0;
    nonPeriodicFoldRecipe.faultThrowMeters = 0.0;
    const ArchetypeLodContext fineLod{};
    const ArchetypeLodContext coarseLod{
        .lodLevel = 5U, .tileEdgeMeters = 1'024.0, .horizontalFilterWidthMeters = 180.0};

    double maximumPeriodBreakMeters = 0.0;
    double maximumFabricWarpDeltaMeters = 0.0;
    double maximumNyquistWarpDeltaMeters = 0.0;
    for (int sampleIndex = 0; sampleIndex < 16; ++sampleIndex) {
        const double dipOffsetMeters = static_cast<double>(sampleIndex) * 7.5;
        const core::Vector3Double positionOne =
            makeColumnLocalWorldPosition(strongAnisotropyColumn, 4.0, 0.0, dipOffsetMeters);
        const core::Vector3Double positionShiftedOneWavelength = makeColumnLocalWorldPosition(
            strongAnisotropyColumn, 4.0, 0.0, dipOffsetMeters + nonPeriodicFoldRecipe.foldWavelengthMeters);
        const StratigraphicWarpSample sampleOne =
            warpStratigraphicSpace3D(positionOne, strongAnisotropyColumn, nonPeriodicFoldRecipe, fineLod);
        const StratigraphicWarpSample sampleShifted = warpStratigraphicSpace3D(
            positionShiftedOneWavelength, strongAnisotropyColumn, nonPeriodicFoldRecipe, fineLod);
        const StratigraphicWarpSample sampleIsotropic =
            warpStratigraphicSpace3D(positionOne, calmIsotropicColumn, nonPeriodicFoldRecipe, fineLod);
        const StratigraphicWarpSample sampleCoarse =
            warpStratigraphicSpace3D(positionOne, strongAnisotropyColumn, nonPeriodicFoldRecipe, coarseLod);
        maximumPeriodBreakMeters = std::max(maximumPeriodBreakMeters, std::abs(sampleShifted.stratigraphicHeightMeters -
                                                                               sampleOne.stratigraphicHeightMeters));
        maximumFabricWarpDeltaMeters =
            std::max(maximumFabricWarpDeltaMeters,
                     std::abs(sampleIsotropic.stratigraphicHeightMeters - sampleOne.stratigraphicHeightMeters));
        maximumNyquistWarpDeltaMeters =
            std::max(maximumNyquistWarpDeltaMeters,
                     std::abs(sampleCoarse.stratigraphicHeightMeters - sampleOne.stratigraphicHeightMeters));
    }

    // 2. Prevailing wind vector breaks windward vs leeward symmetry in both differential erosion and snow accumulation.
    const core::Vector3Double windwardFaceNormal = core::normalizeVector(core::addVectors(
        strongAnisotropyColumn.radialUpUnit, core::scaleVector(strongAnisotropyColumn.prevailingWindAxisUnit, -0.85)));
    const core::Vector3Double windProbePosition = makeColumnLocalWorldPosition(strongAnisotropyColumn, 3.0, -2.0, 5.0);
    const GeologicalFieldSample windwardSample = evaluateGeologicalVolumeStack3D(
        windProbePosition, 0.0, windwardFaceNormal, strongAnisotropyColumn, stratifiedEscarpmentRecipe, fineLod);
    const GeologicalFieldSample leewardSample = evaluateGeologicalVolumeStack3D(
        windProbePosition, 0.0, windwardFaceNormal, reversedWindColumn, stratifiedEscarpmentRecipe, fineLod);
    const double windAsymmetryMeters =
        std::abs(windwardSample.signedDistanceMeters - leewardSample.signedDistanceMeters);

    // 3. 1T == 4T bitwise determinism + SDF-only bitwise parity with full evaluateGeologicalVolumeStack3D.
    constexpr std::size_t probeCount = 512U;
    std::vector<GeologicalFieldSample> singleThreadSamples(probeCount);
    std::vector<GeologicalFieldSample> fourThreadSamples(probeCount);
    const auto computeProbePositionAndBaseDistance = [&](std::size_t probeIndex, double& baseDistanceOut) noexcept {
        const double strikeMeters = static_cast<double>(probeIndex % 16U) * 1.25 - 10.0;
        const double elevationOffsetMeters = static_cast<double>((probeIndex / 16U) % 8U) * 1.1 - 4.0;
        const std::size_t dipRowIndex = probeIndex / 128U;
        const double dipMeters = static_cast<double>(dipRowIndex) * 3.5;
        baseDistanceOut = 0.7071067811865475 * elevationOffsetMeters;
        return makeColumnLocalWorldPosition(strongAnisotropyColumn, strikeMeters, elevationOffsetMeters, dipMeters);
    };
    const auto evaluateProbe = [&](std::size_t probeIndex) noexcept -> GeologicalFieldSample {
        double baseDistance = 0.0;
        const core::Vector3Double queryPosition = computeProbePositionAndBaseDistance(probeIndex, baseDistance);
        return evaluateGeologicalVolumeStack3D(queryPosition, baseDistance, windwardFaceNormal, strongAnisotropyColumn,
                                               foldedThrustBedrockRecipe, fineLod);
    };
    for (std::size_t probeIndex = 0U; probeIndex < probeCount; ++probeIndex) {
        singleThreadSamples[probeIndex] = evaluateProbe(probeIndex);
        double baseDistance = 0.0;
        const core::Vector3Double queryPosition = computeProbePositionAndBaseDistance(probeIndex, baseDistance);
        const double scalarDistance = evaluateGeologicalVolumeStackSignedDistanceMeters(
            queryPosition, baseDistance, windwardFaceNormal, strongAnisotropyColumn, foldedThrustBedrockRecipe,
            fineLod);
        if (std::bit_cast<std::uint64_t>(scalarDistance) !=
            std::bit_cast<std::uint64_t>(singleThreadSamples[probeIndex].signedDistanceMeters)) {
            std::fprintf(stderr, "[FAIL] GeologicalVolumeStack: scalar SDF != full 3D SDF at probe %zu\n", probeIndex);
            return false;
        }
    }
    fourThreadQueue.runBatch(probeCount, [&](std::size_t probeIndex) {
        fourThreadSamples[probeIndex] = evaluateProbe(probeIndex);
    });
    for (std::size_t probeIndex = 0U; probeIndex < probeCount; ++probeIndex) {
        if (!areGeologicalFieldSamplesBitwiseEqual(singleThreadSamples[probeIndex], fourThreadSamples[probeIndex])) {
            std::fprintf(stderr, "[FAIL] GeologicalVolumeStack: warped/anisotropic 1T != 4T at probe %zu\n",
                         probeIndex);
            return false;
        }
    }

    const bool valid = strongAnisotropyColumn.fabricAnisotropyStrength > 0.85 &&
                       strongAnisotropyColumn.windAnisotropyStrength > 0.80 &&
                       calmIsotropicColumn.windAnisotropyStrength == 0.0 && maximumPeriodBreakMeters > 0.5 &&
                       maximumFabricWarpDeltaMeters > 0.10 && maximumNyquistWarpDeltaMeters > 0.10 &&
                       windAsymmetryMeters > 0.02;
    if (!valid) {
        std::fprintf(stderr,
                     "[FAIL] GeologicalVolumeStack: domain warp/anisotropy failed "
                     "(periodBreak=%.3f fabricDelta=%.3f nyquistDelta=%.3f windAsym=%.4f)\n",
                     maximumPeriodBreakMeters, maximumFabricWarpDeltaMeters, maximumNyquistWarpDeltaMeters,
                     windAsymmetryMeters);
    }
    return valid;
}

} // namespace derivean::engine::test::detail
