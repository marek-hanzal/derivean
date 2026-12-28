#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"

#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::horizonEnvelopePyramid {
namespace {

[[nodiscard]] double computeDomainOriginEastMeters(const HorizonEnvelopePyramidSpecification& specification) noexcept {
    return specification.centerOriginEastMeters -
           0.5 * static_cast<double>(specification.baseGridSideCells) * specification.baseCellSpacingMeters;
}

[[nodiscard]] double computeDomainOriginSouthMeters(const HorizonEnvelopePyramidSpecification& specification) noexcept {
    return specification.centerOriginSouthMeters -
           0.5 * static_cast<double>(specification.baseGridSideCells) * specification.baseCellSpacingMeters;
}

[[nodiscard]] bool isInsidePyramidDomain(const HorizonEnvelopePyramidSpecification& specification, double eastMeters,
                                         double southMeters) noexcept {
    const double halfExtentMeters =
        0.5 * static_cast<double>(specification.baseGridSideCells) * specification.baseCellSpacingMeters;
    return std::abs(eastMeters - specification.centerOriginEastMeters) <= halfExtentMeters &&
           std::abs(southMeters - specification.centerOriginSouthMeters) <= halfExtentMeters;
}

[[nodiscard]] double smoothStepWeight(double lowerEdge, double upperEdge, double value) noexcept {
    const double span = upperEdge - lowerEdge;
    if (!(span > 1.0e-9)) {
        return value >= upperEdge ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - lowerEdge) / span, 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] double sampleBilinearRidgePreservingLevelMeters(const HorizonEnvelopePyramid& pyramid, double eastMeters,
                                                              double southMeters, std::uint32_t levelIndex) noexcept {
    const HorizonEnvelopeLevel& level = pyramid.levels[levelIndex];
    const double originEastMeters = computeDomainOriginEastMeters(pyramid.specification);
    const double originSouthMeters = computeDomainOriginSouthMeters(pyramid.specification);
    const double maximumCellIndex = static_cast<double>(level.gridSideCells - 1U);

    // Bilinear interpolation across cell centers (exact on smooth planar flanks).
    const double centeredEast =
        std::clamp((eastMeters - originEastMeters) / level.cellSpacingMeters - 0.5, 0.0, maximumCellIndex);
    const double centeredSouth =
        std::clamp((southMeters - originSouthMeters) / level.cellSpacingMeters - 0.5, 0.0, maximumCellIndex);
    const auto lowerEast = static_cast<std::uint32_t>(std::floor(centeredEast));
    const auto lowerSouth = static_cast<std::uint32_t>(std::floor(centeredSouth));
    const std::uint32_t upperEast = std::min(lowerEast + 1U, level.gridSideCells - 1U);
    const std::uint32_t upperSouth = std::min(lowerSouth + 1U, level.gridSideCells - 1U);
    const double fractionEast = centeredEast - static_cast<double>(lowerEast);
    const double fractionSouth = centeredSouth - static_cast<double>(lowerSouth);

    const auto readDominant = [&](std::uint32_t cellEast, std::uint32_t cellSouth) noexcept {
        return static_cast<double>(
            level.cells[static_cast<std::size_t>(cellSouth) * static_cast<std::size_t>(level.gridSideCells) + cellEast]
                .dominantElevationMeters);
    };
    const double northRow = readDominant(lowerEast, lowerSouth) +
                            fractionEast * (readDominant(upperEast, lowerSouth) - readDominant(lowerEast, lowerSouth));
    const double southRow = readDominant(lowerEast, upperSouth) +
                            fractionEast * (readDominant(upperEast, upperSouth) - readDominant(lowerEast, upperSouth));
    const double bilinearElevationMeters = northRow + fractionSouth * (southRow - northRow);

    // Smoothly pull toward the recorded sub-cell ridge peak location only when strong positive ridge curvature exists.
    const double rawEast = (eastMeters - originEastMeters) / level.cellSpacingMeters;
    const double rawSouth = (southMeters - originSouthMeters) / level.cellSpacingMeters;
    const auto ownerEast =
        static_cast<std::uint32_t>(std::clamp(static_cast<std::int64_t>(std::floor(rawEast)), std::int64_t{0},
                                              static_cast<std::int64_t>(level.gridSideCells - 1U)));
    const auto ownerSouth =
        static_cast<std::uint32_t>(std::clamp(static_cast<std::int64_t>(std::floor(rawSouth)), std::int64_t{0},
                                              static_cast<std::int64_t>(level.gridSideCells - 1U)));
    const HorizonEnvelopeCell& ownerCell =
        level.cells[static_cast<std::size_t>(ownerSouth) * static_cast<std::size_t>(level.gridSideCells) + ownerEast];
    if (static_cast<double>(ownerCell.signedFeatureCurvatureMeters) <= ridgeProminenceBlendStartMeters) {
        return bilinearElevationMeters;
    }

    const double peakEastMeters = originEastMeters + (static_cast<double>(ownerEast) + 0.5) * level.cellSpacingMeters +
                                  static_cast<double>(ownerCell.peakOffsetEastMeters);
    const double peakSouthMeters = originSouthMeters +
                                   (static_cast<double>(ownerSouth) + 0.5) * level.cellSpacingMeters +
                                   static_cast<double>(ownerCell.peakOffsetSouthMeters);
    const double distanceFromPeakMeters = std::hypot(eastMeters - peakEastMeters, southMeters - peakSouthMeters);
    const double radialPullWeight = 1.0 - smoothStepWeight(0.0, 0.5 * level.cellSpacingMeters, distanceFromPeakMeters);
    const double ridgeCurvatureWeight = smoothStepWeight(ridgeProminenceBlendStartMeters, ridgeProminenceBlendEndMeters,
                                                         static_cast<double>(ownerCell.signedFeatureCurvatureMeters));
    const double pullWeight = radialPullWeight * ridgeCurvatureWeight;
    return bilinearElevationMeters +
           pullWeight * (static_cast<double>(ownerCell.dominantElevationMeters) - bilinearElevationMeters);
}

} // namespace

HorizonEnvelopeCell sampleHorizonEnvelopeCell(const HorizonEnvelopePyramid& pyramid, double eastMeters,
                                              double southMeters, std::uint32_t levelIndex) noexcept {
    if (pyramid.levels.empty()) {
        return HorizonEnvelopeCell{};
    }
    const std::uint32_t clampedLevel = std::min(levelIndex, static_cast<std::uint32_t>(pyramid.levels.size() - 1U));
    const HorizonEnvelopeLevel& level = pyramid.levels[clampedLevel];
    const double originEastMeters = computeDomainOriginEastMeters(pyramid.specification);
    const double originSouthMeters = computeDomainOriginSouthMeters(pyramid.specification);
    const double rawEast = (eastMeters - originEastMeters) / level.cellSpacingMeters;
    const double rawSouth = (southMeters - originSouthMeters) / level.cellSpacingMeters;
    const auto eastCell =
        static_cast<std::uint32_t>(std::clamp(static_cast<std::int64_t>(std::floor(rawEast)), std::int64_t{0},
                                              static_cast<std::int64_t>(level.gridSideCells - 1U)));
    const auto southCell =
        static_cast<std::uint32_t>(std::clamp(static_cast<std::int64_t>(std::floor(rawSouth)), std::int64_t{0},
                                              static_cast<std::int64_t>(level.gridSideCells - 1U)));
    return level.cells[static_cast<std::size_t>(southCell) * static_cast<std::size_t>(level.gridSideCells) +
                       static_cast<std::size_t>(eastCell)];
}

double sampleRidgePreservingElevationMeters(const HorizonEnvelopePyramid& pyramid, double eastMeters,
                                            double southMeters, double distanceFromObserverMeters) noexcept {
    if (pyramid.levels.empty()) {
        return 0.0;
    }
    const double desiredFootprintMeters =
        std::max(pyramid.specification.baseCellSpacingMeters, std::max(distanceFromObserverMeters, 0.0) * 0.015);
    const double ratio = desiredFootprintMeters / pyramid.specification.baseCellSpacingMeters;
    const double maximumLevel = static_cast<double>(pyramid.levels.size() - 1U);
    const double continuousLevel = std::clamp(std::log2(std::max(1.0, ratio)), 0.0, maximumLevel);
    const auto lowerLevel = static_cast<std::uint32_t>(std::floor(continuousLevel));
    const std::uint32_t upperLevel = std::min(lowerLevel + 1U, static_cast<std::uint32_t>(pyramid.levels.size() - 1U));
    const double levelFraction = continuousLevel - static_cast<double>(lowerLevel);

    const double lowerElevationMeters =
        sampleBilinearRidgePreservingLevelMeters(pyramid, eastMeters, southMeters, lowerLevel);
    if (lowerLevel == upperLevel || levelFraction <= 1.0e-6) {
        return lowerElevationMeters;
    }
    const double upperElevationMeters =
        sampleBilinearRidgePreservingLevelMeters(pyramid, eastMeters, southMeters, upperLevel);
    return lowerElevationMeters + levelFraction * (upperElevationMeters - lowerElevationMeters);
}

HorizonElevationConeSample evaluateDirectionalHorizonCone(const HorizonEnvelopePyramid& pyramid,
                                                          double observerEastMeters, double observerSouthMeters,
                                                          double observerElevationMeters, double azimuthRadians,
                                                          double maximumRangeMeters) noexcept {
    HorizonElevationConeSample coneSample{};
    if (pyramid.levels.empty() || !(maximumRangeMeters > 0.0)) {
        return coneSample;
    }

    const double directionEast = std::cos(azimuthRadians);
    const double directionSouth = std::sin(azimuthRadians);
    const double stepSpacingMeters = pyramid.specification.baseCellSpacingMeters;
    const double planetRadiusMeters = pyramid.specification.planetRadiusMeters;

    double bestAngleRadians = -std::numeric_limits<double>::infinity();
    double marchDistanceMeters = stepSpacingMeters;

    while (marchDistanceMeters <= maximumRangeMeters + 1.0e-6) {
        const double clampedDistanceMeters = std::min(marchDistanceMeters, maximumRangeMeters);
        const double sampleEastMeters = observerEastMeters + directionEast * clampedDistanceMeters;
        const double sampleSouthMeters = observerSouthMeters + directionSouth * clampedDistanceMeters;
        if (!isInsidePyramidDomain(pyramid.specification, sampleEastMeters, sampleSouthMeters)) {
            break;
        }

        const std::uint32_t levelIndex =
            clampedDistanceMeters > 8.0 * stepSpacingMeters && pyramid.levels.size() > 1U ? 1U : 0U;
        const HorizonEnvelopeCell cell =
            sampleHorizonEnvelopeCell(pyramid, sampleEastMeters, sampleSouthMeters, levelIndex);
        const double ridgeElevationMeters = static_cast<double>(cell.maximumElevationMeters);
        const double curvatureDropMeters =
            computeSphericalCurvatureDropMeters(clampedDistanceMeters, planetRadiusMeters);
        const double curvedElevationMeters = ridgeElevationMeters + curvatureDropMeters;
        const double apparentAngleRadians =
            std::atan2(curvedElevationMeters - observerElevationMeters, clampedDistanceMeters);

        if (apparentAngleRadians > bestAngleRadians) {
            bestAngleRadians = apparentAngleRadians;
            coneSample.maximumElevationAngleRadians = static_cast<float>(apparentAngleRadians);
            coneSample.blockingRidgeDistanceMeters = static_cast<float>(clampedDistanceMeters);
            coneSample.blockingRidgeElevationMeters = static_cast<float>(ridgeElevationMeters);
            coneSample.curvedBlockingElevationMeters = static_cast<float>(curvedElevationMeters);
        }

        if (clampedDistanceMeters >= maximumRangeMeters) {
            break;
        }
        marchDistanceMeters += stepSpacingMeters;
    }

    return coneSample;
}

double evaluateDistantRidgeShadowVisibility(const HorizonEnvelopePyramid& pyramid, double sampleEastMeters,
                                            double sampleSouthMeters, double sampleElevationMeters,
                                            glm::dvec3 solarDirectionUnit, double maximumRangeMeters,
                                            double solarAngularRadiusRadians) noexcept {
    const double solarLength = glm::length(solarDirectionUnit);
    if (!(solarLength > 1.0e-9) || pyramid.levels.empty()) {
        return 1.0;
    }
    const glm::dvec3 unitSun = solarDirectionUnit / solarLength;
    const double horizontalLength = std::hypot(unitSun.x, unitSun.z);
    if (horizontalLength <= 1.0e-7) {
        return unitSun.y >= 0.0 ? 1.0 : 0.0;
    }
    const double solarElevationAngleRadians = std::atan2(unitSun.y, horizontalLength);
    const double solarAzimuthRadians = std::atan2(unitSun.z, unitSun.x);
    const HorizonElevationConeSample coneSample = evaluateDirectionalHorizonCone(
        pyramid, sampleEastMeters, sampleSouthMeters, sampleElevationMeters, solarAzimuthRadians, maximumRangeMeters);

    const double marginRadians =
        solarElevationAngleRadians - static_cast<double>(coneSample.maximumElevationAngleRadians);
    const double penumbraHalfAngleRadians = std::max(solarAngularRadiusRadians, 1.0e-5);
    return smoothStepWeight(-penumbraHalfAngleRadians, penumbraHalfAngleRadians, marginRadians);
}

} // namespace derivean::engine::horizonEnvelopePyramid
