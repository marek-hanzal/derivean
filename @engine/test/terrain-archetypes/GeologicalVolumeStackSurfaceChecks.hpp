#pragma once

#include "terrain-archetypes/GeologicalVolumeStackTestHelpers.hpp"
#include "terrain-archetypes/constant/GeologicalStackPresets.hpp"
#include "terrain-archetypes/fn/EvaluateGeologicalVolumeStack.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>

namespace derivean::engine::test::detail {

[[nodiscard]] inline bool verifyVolumeStackBrittleConjugateFractures() {
    using namespace terrainArchetypes;
    const OwnedGeologicalColumnStack brittleColumn = makeUniformCompetenceColumnFixture(0.84f, 0.88f);
    const OwnedGeologicalColumnStack ductileColumn = makeUniformCompetenceColumnFixture(0.24f, 0.12f);
    GeologicalStackRecipe recipe = jointedBlockyBedrockRecipe;
    recipe.beddingTiltDegrees = 0.0;
    recipe.foldAmplitudeMeters = 0.0;
    recipe.faultSpacingMeters = 0.0;
    recipe.talusDepositThicknessMeters = 0.0;
    recipe.soilMantleCapThicknessMeters = 0.0;
    recipe.snowAccumulationThicknessMeters = 0.0;

    const core::Vector3Double flatUpNormal{0.0, 1.0, 0.0};
    const ArchetypeLodContext fineLevelOfDetail{};
    constexpr double shallowSolidDepthSignedDistanceMeters = -0.35;

    float maximumBrittleProximity = 0.0f;
    bool sawFirstSolidBlock = false;
    bool sawOpenFractureAir = false;
    bool sawSecondSolidBlock = false;
    float maximumDuctileProximity = 0.0f;
    bool ductileRemainedSolid = true;

    for (int stepIndex = 0; stepIndex <= 200; ++stepIndex) {
        const double dipMeters = static_cast<double>(stepIndex) * 0.1;
        const core::Vector3Double positionMeters = makeColumnLocalWorldPosition(brittleColumn, 0.0, -0.35, dipMeters);
        const GeologicalFieldSample brittleSample =
            evaluateGeologicalVolumeStack3D(positionMeters, shallowSolidDepthSignedDistanceMeters, flatUpNormal,
                                            brittleColumn, recipe, fineLevelOfDetail);
        const GeologicalFieldSample ductileSample =
            evaluateGeologicalVolumeStack3D(positionMeters, shallowSolidDepthSignedDistanceMeters, flatUpNormal,
                                            ductileColumn, recipe, fineLevelOfDetail);

        maximumBrittleProximity = std::max(maximumBrittleProximity, brittleSample.fractureProximity);
        if (!sawFirstSolidBlock && brittleSample.signedDistanceMeters < -0.10) {
            sawFirstSolidBlock = true;
        } else if (sawFirstSolidBlock && !sawOpenFractureAir && brittleSample.signedDistanceMeters > 0.02) {
            sawOpenFractureAir = true;
        } else if (sawOpenFractureAir && brittleSample.signedDistanceMeters < -0.10) {
            sawSecondSolidBlock = true;
        }
        maximumDuctileProximity = std::max(maximumDuctileProximity, ductileSample.fractureProximity);
        if (std::abs(ductileSample.signedDistanceMeters - shallowSolidDepthSignedDistanceMeters) > 1.0e-9) {
            ductileRemainedSolid = false;
        }
    }

    const bool valid = maximumBrittleProximity > 0.80f && sawFirstSolidBlock && sawOpenFractureAir &&
                       sawSecondSolidBlock && maximumDuctileProximity == 0.0f && ductileRemainedSolid;
    if (!valid) {
        std::fprintf(stderr,
                     "[FAIL] GeologicalVolumeStack: Pass 4 fracture proof failed "
                     "(brittleProximity=%.3f blocks=%d/%d/%d ductileProximity=%.3f ductileIntact=%d)\n",
                     maximumBrittleProximity, sawFirstSolidBlock ? 1 : 0, sawOpenFractureAir ? 1 : 0,
                     sawSecondSolidBlock ? 1 : 0, maximumDuctileProximity, ductileRemainedSolid ? 1 : 0);
    }
    return valid;
}

[[nodiscard]] inline bool verifyVolumeStackSurficialMantleAndNyquistLod() {
    using namespace terrainArchetypes;
    constexpr double degreesToRadians = std::numbers::pi / 180.0;

    // 5a: ~35 deg talus repose wedge beneath a 65 deg cliff face.
    OwnedGeologicalColumnStack cliffColumn = makeUniformCompetenceColumnFixture(0.85f, 0.80f);
    cliffColumn.columnStack.localSlopeGradient = 2.2f;
    GeologicalStackRecipe talusRecipe{};
    talusRecipe.softLayerRecessDepthMeters = 0.0;
    talusRecipe.hardLedgeProtrusionMeters = 0.0;
    talusRecipe.conjugateJointSetCount = 0U;
    talusRecipe.talusReposeAngleDegrees = 35.0;
    talusRecipe.talusDepositThicknessMeters = 4.0;
    talusRecipe.soilMantleCapThicknessMeters = 0.0;
    talusRecipe.snowAccumulationThicknessMeters = 0.0;

    const double cliffAngleRadians = 65.0 * degreesToRadians;
    const double sineCliff = std::sin(cliffAngleRadians);
    const double cosineCliff = std::cos(cliffAngleRadians);
    const core::Vector3Double cliffNormal{sineCliff, cosineCliff, 0.0};
    const auto findSurfaceOffsetAtDip = [&](double dipMeters, std::uint8_t& depositKindOut) noexcept -> double {
        double lowerOffset = -12.0;
        double upperOffset = 4.0;
        for (int iteration = 0; iteration < 32; ++iteration) {
            const double midpointOffset = 0.5 * (lowerOffset + upperOffset);
            const double baseSignedDistance = dipMeters * sineCliff + midpointOffset * cosineCliff;
            const GeologicalFieldSample sample = evaluateGeologicalVolumeStack3D(
                makeColumnLocalWorldPosition(cliffColumn, 0.0, midpointOffset, dipMeters), baseSignedDistance,
                cliffNormal, cliffColumn, talusRecipe, ArchetypeLodContext{});
            depositKindOut = sample.surficialDepositKind;
            if (sample.signedDistanceMeters < 0.0) {
                lowerOffset = midpointOffset;
            } else {
                upperOffset = midpointOffset;
            }
        }
        return 0.5 * (lowerOffset + upperOffset);
    };
    std::uint8_t talusKindOne = surficialDepositKindNone;
    std::uint8_t talusKindTwo = surficialDepositKindNone;
    const double talusHeightOne = findSurfaceOffsetAtDip(1.5, talusKindOne);
    const double talusHeightTwo = findSurfaceOffsetAtDip(3.5, talusKindTwo);
    const double measuredTalusSlope = std::abs(talusHeightTwo - talusHeightOne) / 2.0;

    // 5b & 5c: 3D soil cap adds positive thickness; zero snow at 300 K vs positive snow at 260 K.
    OwnedGeologicalColumnStack moistColumn = makeUniformCompetenceColumnFixture(0.60f, 0.50f);
    moistColumn.columnStack.soilThicknessMeters = 0.80f;
    moistColumn.columnStack.poreMoistureFraction = 0.75f;
    moistColumn.columnStack.vegetationCoverFactor = 0.70f;
    moistColumn.columnStack.snowThicknessMeters = 0.85f;
    moistColumn.columnStack.surfaceTemperatureKelvin = 300.0f;
    OwnedGeologicalColumnStack bareDryColumn = moistColumn;
    bareDryColumn.columnStack.soilThicknessMeters = 0.0f;
    bareDryColumn.columnStack.snowThicknessMeters = 0.0f;
    OwnedGeologicalColumnStack coldSnowColumn = bareDryColumn;
    coldSnowColumn.columnStack.snowThicknessMeters = 0.85f;
    coldSnowColumn.columnStack.surfaceTemperatureKelvin = 260.0f;
    OwnedGeologicalColumnStack warmSoilOnlyColumn = moistColumn;
    warmSoilOnlyColumn.columnStack.snowThicknessMeters = 0.0f;

    const core::Vector3Double gentleSlopeNormal = core::normalizeVector(core::Vector3Double{0.20, 1.0, 0.0});
    const core::Vector3Double surfacePosition = makeColumnLocalWorldPosition(moistColumn, 0.0, 0.0, 0.0);
    const GeologicalFieldSample bareSample = evaluateGeologicalVolumeStack3D(
        surfacePosition, 0.0, gentleSlopeNormal, bareDryColumn, mantledHillslopeRecipe, ArchetypeLodContext{});
    const GeologicalFieldSample warmSoilAndZeroSnowSample = evaluateGeologicalVolumeStack3D(
        surfacePosition, 0.0, gentleSlopeNormal, moistColumn, mantledHillslopeRecipe, ArchetypeLodContext{});
    const GeologicalFieldSample warmSoilOnlySample = evaluateGeologicalVolumeStack3D(
        surfacePosition, 0.0, gentleSlopeNormal, warmSoilOnlyColumn, mantledHillslopeRecipe, ArchetypeLodContext{});
    const GeologicalFieldSample coldSnowSample = evaluateGeologicalVolumeStack3D(
        surfacePosition, 0.0, gentleSlopeNormal, coldSnowColumn, mantledHillslopeRecipe, ArchetypeLodContext{});

    // 6: Coarse LOD (horizontalFilterWidthMeters = 200 m) disables sub-grid overhangs while preserving s(x, y, z).
    const OwnedGeologicalColumnStack overhangColumn = makeStratifiedOverhangColumnFixture();
    GeologicalStackRecipe nyquistRecipe = stratifiedEscarpmentRecipe;
    nyquistRecipe.talusDepositThicknessMeters = 0.0;
    nyquistRecipe.soilMantleCapThicknessMeters = 0.0;
    nyquistRecipe.snowAccumulationThicknessMeters = 0.0;
    const ArchetypeLodContext coarseLevelOfDetail{
        .lodLevel = 3U, .tileEdgeMeters = 1'024.0, .horizontalFilterWidthMeters = 200.0};
    const core::Vector3Double overhangProbe = makeColumnLocalWorldPosition(overhangColumn, 2.0, -4.0, 3.0);
    const core::Vector3Double diagonalNormal = core::normalizeVector(core::Vector3Double{1.0, 1.0, 0.0});
    const GeologicalFieldSample fineOverhangSample = evaluateGeologicalVolumeStack3D(
        overhangProbe, 0.85, diagonalNormal, overhangColumn, nyquistRecipe, ArchetypeLodContext{});
    const GeologicalFieldSample coarseLevelOfDetailSample = evaluateGeologicalVolumeStack3D(
        overhangProbe, 0.85, diagonalNormal, overhangColumn, nyquistRecipe, coarseLevelOfDetail);
    const GeologicalFieldSample bandBProjection = evaluateGeologicalSurfaceProjection(
        overhangProbe, diagonalNormal, overhangColumn, nyquistRecipe, coarseLevelOfDetail);
    const GeologicalFieldSample bandBMatchingFine = evaluateGeologicalSurfaceProjection(
        overhangProbe, diagonalNormal, overhangColumn, nyquistRecipe, ArchetypeLodContext{});

    const bool valid =
        talusKindOne == surficialDepositKindTalus && talusKindTwo == surficialDepositKindTalus &&
        measuredTalusSlope >= 0.55 && measuredTalusSlope <= 0.82 &&
        warmSoilAndZeroSnowSample.signedDistanceMeters < bareSample.signedDistanceMeters - 0.25 &&
        warmSoilAndZeroSnowSample.surficialDepositKind == surficialDepositKindSoilMantle &&
        areGeologicalFieldSamplesBitwiseEqual(warmSoilAndZeroSnowSample, warmSoilOnlySample) &&
        coldSnowSample.signedDistanceMeters < bareSample.signedDistanceMeters - 0.25 &&
        coldSnowSample.surficialDepositKind == surficialDepositKindSnowMantle &&
        isGeologicalFieldSampleFiniteAndBounded(coarseLevelOfDetailSample) &&
        std::abs(coarseLevelOfDetailSample.signedDistanceMeters - 0.85) < 1.0e-9 &&
        coarseLevelOfDetailSample.fractureProximity == 0.0f &&
        bandBProjection.stratigraphicHeightMeters == coarseLevelOfDetailSample.stratigraphicHeightMeters &&
        bandBMatchingFine.stratigraphicHeightMeters == fineOverhangSample.stratigraphicHeightMeters &&
        std::abs(coarseLevelOfDetailSample.stratigraphicHeightMeters - fineOverhangSample.stratigraphicHeightMeters) <
            12.0;
    if (!valid) {
        std::fprintf(stderr,
                     "[FAIL] GeologicalVolumeStack: Pass 5 / LOD check failed "
                     "(talusSlope=%.3f kinds=%u/%u soilDistance=%.3f coldSnowDistance=%.3f coarseDistance=%.3f)\n",
                     measuredTalusSlope, static_cast<unsigned>(talusKindOne), static_cast<unsigned>(talusKindTwo),
                     warmSoilAndZeroSnowSample.signedDistanceMeters, coldSnowSample.signedDistanceMeters,
                     coarseLevelOfDetailSample.signedDistanceMeters);
    }
    return valid;
}

} // namespace derivean::engine::test::detail
