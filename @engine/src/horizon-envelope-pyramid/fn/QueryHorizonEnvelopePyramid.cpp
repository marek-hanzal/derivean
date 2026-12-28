#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"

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
    const auto selectedLevel = static_cast<std::uint32_t>(
        std::clamp(std::floor(std::log2(std::max(1.0, ratio))), 0.0, static_cast<double>(pyramid.levels.size() - 1U)));
    const HorizonEnvelopeCell cell = sampleHorizonEnvelopeCell(pyramid, eastMeters, southMeters, selectedLevel);
    return static_cast<double>(cell.dominantElevationMeters);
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
    const double normalized =
        std::clamp((marginRadians + penumbraHalfAngleRadians) / (2.0 * penumbraHalfAngleRadians), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

} // namespace derivean::engine::horizonEnvelopePyramid
