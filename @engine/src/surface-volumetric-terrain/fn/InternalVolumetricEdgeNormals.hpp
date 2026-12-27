#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// One-pass analytical 3D gradient of the planet-fixed volumetric bedrock/strata/talus shell for QEF normals.
[[nodiscard]] inline glm::dvec3 evaluatePreparedVolumetricAnalyticalGradient(
    const PreparedVolumetricColumn& prepared, double elevationMeters, glm::dvec3 chartEastUnit,
    glm::dvec3 chartSouthUnit, double stratigraphicOffsetGradientEast, double stratigraphicOffsetGradientSouth,
    const StratigraphicWaveTable* strataTable) noexcept {
    if (prepared.sculptingWeight <= 1.0e-6) {
        return glm::dvec3{-prepared.macroGradientEast, 1.0, -prepared.macroGradientSouth};
    }
    const glm::dvec3 baseGradient{-prepared.macroGradientEast * prepared.cosineSlope, prepared.cosineSlope,
                                  -prepared.macroGradientSouth * prepared.cosineSlope};
    glm::dvec3 gradient = baseGradient;
    const double baseDistance = (elevationMeters - prepared.solidBedElevationMeters) * prepared.cosineSlope;
    if (prepared.strataStrength > 1.0e-5) {
        const VolumetricAttachmentSample attachment = evaluateStrataAttachmentEnvelope(baseDistance, true);
        if (attachment.weight > 1.0e-6 || attachment.derivativePerMeter != 0.0) {
            const double foldPhase = 0.22 * elevationMeters + 0.35 * prepared.tectonicFoldWarpMeters;
            const double stratigraphicCoordinate = elevationMeters + prepared.beddingDipOffsetMeters +
                                                   prepared.tectonicFoldWarpMeters +
                                                   0.28 * fastVolumetricSineRadians(foldPhase);
            const EvaluatedStrataResponse strata = evaluateStrataResponseAtCoordinate(
                stratigraphicCoordinate, prepared.compositionBias, prepared.planetSeed, true, strataTable);
            const double lateralScale = strata.combinedWave >= 0.0 ? volumetricMaximumCaprockProtrusionMeters
                                                                   : volumetricMaximumShaleRecessionMeters;
            const double lateralDisplacementMeters =
                std::clamp(prepared.strataStrength * lateralScale * (strata.combinedWave / 1.25),
                           -volumetricMaximumShaleRecessionMeters, volumetricMaximumCaprockProtrusionMeters);
            const double projectedShiftMeters = lateralDisplacementMeters * prepared.sineSlope;
            gradient -= (projectedShiftMeters * attachment.derivativePerMeter) * baseGradient;
            const double factor = -(prepared.strataStrength * (lateralScale / 1.25) * strata.combinedDerivative) *
                                  prepared.sineSlope * attachment.weight;
            gradient.y += factor * (1.0 + 0.28 * 0.22 * fastVolumetricCosineRadians(foldPhase));
            gradient.x += factor * stratigraphicOffsetGradientEast;
            gradient.z += factor * stratigraphicOffsetGradientSouth;
        }
    }
    if (prepared.talusWeight > 1.0e-3) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            gradient -= (prepared.talusWeight * talusAttachment * volumetricMaximumTalusReliefMeters) *
                        evaluateAngularTalusRubbleGradient(
                            prepared.planetFixedSurfaceMeters, prepared.surfaceDirectionUnit, elevationMeters,
                            chartEastUnit, chartSouthUnit, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
        }
    }
    return gradient;
}

// Computes O(1) analytical bilinear horizontal partial derivatives of (beddingDipOffsetMeters + tectonicFoldWarpMeters)
// across the 4 enclosing corners of columnGrid.cornerColumns.
[[nodiscard]] inline glm::dvec2 sampleStratigraphicOffsetHorizontalGradient(
    const VolumetricTerrainColumnGrid& columnGrid, glm::dvec3 crossingMeters,
    const double* hoistedStratigraphicOffsets = nullptr) noexcept {
    const std::uint32_t cornerCount = columnGrid.cornerCountPerSide;
    if (cornerCount < 2U || !(columnGrid.voxelSpacingMeters > 0.0) ||
        (hoistedStratigraphicOffsets == nullptr &&
         columnGrid.cornerColumns.size() < static_cast<std::size_t>(cornerCount) * cornerCount)) {
        return {0.0, 0.0};
    }
    const double inverseSpacing = 1.0 / columnGrid.voxelSpacingMeters;
    const double apronOffset = static_cast<double>(volumetricBrickApronCells) * columnGrid.voxelSpacingMeters;
    const double upperBound = static_cast<double>(cornerCount - 1U);
    const double eastGrid = std::clamp(
        (crossingMeters.x - (static_cast<double>(columnGrid.originEastMeters) - apronOffset)) * inverseSpacing, 0.0,
        upperBound);
    const double southGrid = std::clamp(
        (crossingMeters.z - (static_cast<double>(columnGrid.originSouthMeters) - apronOffset)) * inverseSpacing, 0.0,
        upperBound);
    const auto cellEast = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(eastGrid)), cornerCount - 2U);
    const auto cellSouth = std::min<std::uint32_t>(static_cast<std::uint32_t>(std::floor(southGrid)), cornerCount - 2U);
    const double weightEast = eastGrid - static_cast<double>(cellEast);
    const double weightSouth = southGrid - static_cast<double>(cellSouth);
    const std::size_t row = static_cast<std::size_t>(cellSouth) * cornerCount + cellEast;
    const auto stratigraphicOffset = [&](std::size_t slot) noexcept {
        if (hoistedStratigraphicOffsets != nullptr) {
            return hoistedStratigraphicOffsets[slot];
        }
        return columnGrid.cornerColumns[slot].beddingDipOffsetMeters +
               columnGrid.cornerColumns[slot].tectonicFoldWarpMeters;
    };
    const double offsetNorthWest = stratigraphicOffset(row);
    const double offsetNorthEast = stratigraphicOffset(row + 1U);
    const double offsetSouthWest = stratigraphicOffset(row + cornerCount);
    const double offsetSouthEast = stratigraphicOffset(row + cornerCount + 1U);
    return {
        ((1.0 - weightSouth) * (offsetNorthEast - offsetNorthWest) +
         weightSouth * (offsetSouthEast - offsetSouthWest)) *
            inverseSpacing,
        ((1.0 - weightEast) * (offsetSouthWest - offsetNorthWest) + weightEast * (offsetSouthEast - offsetNorthEast)) *
            inverseSpacing,
    };
}

// Evaluates unit Hermite normal at a sign-changing edge crossing: analytical 3D gradient on bedrock cliffs, central
// 6-tap column-grid finite differences on localized clay cracks & glacier crevasses (bit-exact across brick aprons).
[[nodiscard]] inline glm::dvec3 evaluateVolumetricEdgeCrossingNormal(
    const VolumetricTerrainColumnGrid& columnGrid, const PreparedVolumetricColumn& baseColumn,
    glm::dvec3 crossingMeters, glm::dvec3 startMeters, glm::dvec3 endMeters, double startDistance,
    double normalStepMeters, const StratigraphicWaveTable* strataTable,
    const double* hoistedStratigraphicOffsets = nullptr) noexcept {
    const auto sampleFastAtElevation = [&](const PreparedVolumetricColumn& column,
                                           const HoistedColumnVerticalProjection& projection,
                                           double elevationY) noexcept {
        const double verticalWarp = 0.22 * fastVolumetricSineRadians(0.38 * elevationY);
        const double conjugateOffset = 0.45 * elevationY - 0.75 * verticalWarp;
        const double tertiaryOffset = -0.35 * elevationY + 0.60 * verticalWarp;
        return evaluatePreparedVolumetricSignedDistanceFast(column, projection, elevationY, verticalWarp,
                                                            conjugateOffset, tertiaryOffset, strataTable);
    };
    glm::dvec3 gradient{};
    if (baseColumn.clayCrackCarveDepthMeters > 0.0 || baseColumn.glacierCrevasseFraction > 0.0) {
        const auto sampleHorizontal = [&](double offsetEast, double offsetSouth) noexcept {
            const glm::dvec2 point{crossingMeters.x + offsetEast, crossingMeters.z + offsetSouth};
            const PreparedVolumetricColumn neighbor =
                prepareVolumetricColumn(interpolateVolumetricTerrainColumn(columnGrid, point));
            return sampleFastAtElevation(neighbor, buildHoistedColumnVerticalProjection(neighbor), crossingMeters.y);
        };
        const HoistedColumnVerticalProjection baseProjection = buildHoistedColumnVerticalProjection(baseColumn);
        gradient = glm::dvec3{
            sampleHorizontal(normalStepMeters, 0.0) - sampleHorizontal(-normalStepMeters, 0.0),
            sampleFastAtElevation(baseColumn, baseProjection, crossingMeters.y + normalStepMeters) -
                sampleFastAtElevation(baseColumn, baseProjection, crossingMeters.y - normalStepMeters),
            sampleHorizontal(0.0, normalStepMeters) - sampleHorizontal(0.0, -normalStepMeters),
        };
    } else {
        const glm::dvec2 stratigraphicOffsetGradient =
            (baseColumn.sculptingWeight > 1.0e-6 && baseColumn.strataStrength > 1.0e-5)
                ? sampleStratigraphicOffsetHorizontalGradient(columnGrid, crossingMeters, hoistedStratigraphicOffsets)
                : glm::dvec2{0.0, 0.0};
        gradient = evaluatePreparedVolumetricAnalyticalGradient(
            baseColumn, crossingMeters.y, columnGrid.chartEastUnit, columnGrid.chartSouthUnit,
            stratigraphicOffsetGradient.x, stratigraphicOffsetGradient.y, strataTable);
        if (baseColumn.snowThicknessScaleMeters > 0.005 || baseColumn.fractureActivity > 0.01) {
            const HoistedColumnVerticalProjection baseProjection = buildHoistedColumnVerticalProjection(baseColumn);
            const double upperDistance =
                sampleFastAtElevation(baseColumn, baseProjection, crossingMeters.y + normalStepMeters);
            const double lowerDistance =
                sampleFastAtElevation(baseColumn, baseProjection, crossingMeters.y - normalStepMeters);
            gradient.y = (upperDistance - lowerDistance) / (2.0 * normalStepMeters);
        }
    }

    const double lengthSquared = glm::dot(gradient, gradient);
    if (std::isfinite(lengthSquared) && lengthSquared >= dualContouring::minimumHermiteNormalLengthSquared) {
        return gradient / std::sqrt(lengthSquared);
    }
    const glm::dvec3 edgeDirection = glm::normalize(endMeters - startMeters);
    return dualContouring::isSignedDistanceSolid(startDistance) ? edgeDirection : -edgeDirection;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
