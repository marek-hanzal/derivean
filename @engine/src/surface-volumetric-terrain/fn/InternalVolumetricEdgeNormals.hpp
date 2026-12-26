#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "math/fn/Smoothstep.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricSignedDistanceFast.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// One-pass analytical 3D gradient of the volumetric bedrock/strata/talus shell for zero-extra-evaluation QEF normals.
[[nodiscard]] inline glm::dvec3 evaluatePreparedVolumetricAnalyticalGradient(
    const PreparedVolumetricColumn& prepared, glm::dvec3 pointChartMeters,
    const StratigraphicWaveTable* strataTable) noexcept {
    if (prepared.sculptingWeight <= 1.0e-6) {
        return glm::dvec3{-prepared.macroGradientEast, 1.0, -prepared.macroGradientSouth};
    }
    const glm::dvec3 baseGradient{-prepared.macroGradientEast * prepared.cosineSlope, prepared.cosineSlope,
                                  -prepared.macroGradientSouth * prepared.cosineSlope};
    glm::dvec3 gradient = baseGradient;
    const double baseDistance = (pointChartMeters.y - prepared.solidBedElevationMeters) * prepared.cosineSlope;
    if (prepared.strataStrength > 1.0e-5) {
        const VolumetricAttachmentSample attachment = evaluateStrataAttachmentEnvelope(baseDistance, true);
        if (attachment.weight > 1.0e-6 || attachment.derivativePerMeter != 0.0) {
            const double crossStrike =
                pointChartMeters.x * (-prepared.strikeSouth) + pointChartMeters.z * prepared.strikeEast;
            const double foldPhase = 0.22 * pointChartMeters.y + 0.35 * prepared.tectonicFoldWarpMeters;
            const double stratigraphicCoordinate = pointChartMeters.y + crossStrike * prepared.tangentBeddingDip +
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
            gradient.x += factor * (-prepared.strikeSouth * prepared.tangentBeddingDip);
            gradient.y += factor * (1.0 + 0.28 * 0.22 * fastVolumetricCosineRadians(foldPhase));
            gradient.z += factor * (prepared.strikeEast * prepared.tangentBeddingDip);
        }
    }
    if (prepared.talusWeight > 1.0e-3) {
        const double talusAttachment = 1.0 - simulation::math::evaluateSmoothStep(0.25, 0.95, std::abs(baseDistance));
        if (talusAttachment > 1.0e-4) {
            gradient -=
                (prepared.talusWeight * talusAttachment * volumetricMaximumTalusReliefMeters) *
                evaluateAngularTalusRubbleGradient(pointChartMeters, prepared.planetSeed ^ 0xBB67AE8584CAA73BULL);
        }
    }
    return gradient;
}

// Evaluates unit Hermite normal at a sign-changing edge crossing: analytical 3D gradient on bedrock cliffs, central
// 6-tap column-grid finite differences on localized clay cracks & glacier crevasses (bit-exact across brick aprons).
[[nodiscard]] inline glm::dvec3 evaluateVolumetricEdgeCrossingNormal(
    const VolumetricTerrainColumnGrid& columnGrid, const PreparedVolumetricColumn& baseColumn,
    glm::dvec3 crossingMeters, glm::dvec3 startMeters, glm::dvec3 endMeters, double startDistance,
    double normalStepMeters, const StratigraphicWaveTable* strataTable) noexcept {
    const auto sampleFastAtElevation = [&](const PreparedVolumetricColumn& column, double chartEast, double chartSouth,
                                           double elevationY) noexcept {
        const double verticalWarp = 0.22 * fastVolumetricSineRadians(0.38 * elevationY);
        const double conjugateOffset = 0.45 * elevationY - 0.75 * verticalWarp;
        return evaluatePreparedVolumetricSignedDistanceFast(
            column, buildHoistedColumnVerticalProjection(column, chartEast, chartSouth), elevationY, verticalWarp,
            conjugateOffset, strataTable);
    };
    glm::dvec3 gradient{};
    if (baseColumn.clayCrackCarveDepthMeters > 0.0 || baseColumn.glacierCrevasseFraction > 0.0) {
        const auto sampleHorizontal = [&](double offsetEast, double offsetSouth) noexcept {
            const glm::dvec2 point{crossingMeters.x + offsetEast, crossingMeters.z + offsetSouth};
            const PreparedVolumetricColumn neighbor =
                prepareVolumetricColumn(interpolateVolumetricTerrainColumn(columnGrid, point), point);
            return sampleFastAtElevation(neighbor, point.x, point.y, crossingMeters.y);
        };
        gradient = glm::dvec3{
            sampleHorizontal(normalStepMeters, 0.0) - sampleHorizontal(-normalStepMeters, 0.0),
            sampleFastAtElevation(baseColumn, crossingMeters.x, crossingMeters.z, crossingMeters.y + normalStepMeters) -
                sampleFastAtElevation(baseColumn, crossingMeters.x, crossingMeters.z,
                                      crossingMeters.y - normalStepMeters),
            sampleHorizontal(0.0, normalStepMeters) - sampleHorizontal(0.0, -normalStepMeters),
        };
    } else {
        gradient = evaluatePreparedVolumetricAnalyticalGradient(baseColumn, crossingMeters, strataTable);
        if (baseColumn.snowThicknessScaleMeters > 0.005 || baseColumn.fractureActivity > 0.01) {
            const double upperDistance = sampleFastAtElevation(baseColumn, crossingMeters.x, crossingMeters.z,
                                                               crossingMeters.y + normalStepMeters);
            const double lowerDistance = sampleFastAtElevation(baseColumn, crossingMeters.x, crossingMeters.z,
                                                               crossingMeters.y - normalStepMeters);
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
