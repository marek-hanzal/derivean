#include "surface-explorer/fn/SurfaceSupport.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceExplorer {
namespace {

constexpr int maximumFootprintCornersPerSide = 2 * detail::surfaceFootprintExtentCells + 3;
constexpr int footprintPerimeterSampleCount = 64;

[[nodiscard]] const std::array<glm::dvec2, footprintPerimeterSampleCount>& readUnitCirclePerimeterOffsets() noexcept {
    static const std::array<glm::dvec2, footprintPerimeterSampleCount> offsets = []() noexcept {
        std::array<glm::dvec2, footprintPerimeterSampleCount> table{};
        for (int sampleIndex = 0; sampleIndex < footprintPerimeterSampleCount; ++sampleIndex) {
            const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(sampleIndex)) /
                                        static_cast<double>(footprintPerimeterSampleCount);
            table[static_cast<std::size_t>(sampleIndex)] = {std::cos(angleRadians), std::sin(angleRadians)};
        }
        return table;
    }();
    return offsets;
}

struct FootprintCornerGrid {
    int minimumCornerEast = 0;
    int maximumCornerEast = 0;
    int minimumCornerSouth = 0;
    int maximumCornerSouth = 0;
    std::array<std::array<double, maximumFootprintCornersPerSide>, maximumFootprintCornersPerSide> cornerElevations{};

    void populate(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief) noexcept {
        const double scale = static_cast<double>(surfaceCellsPerMeter);
        const glm::dvec2 minimumChartMeters = explorer.chartMeters - glm::dvec2{detail::surfaceFootprintReachMeters};
        const glm::dvec2 maximumChartMeters = explorer.chartMeters + glm::dvec2{detail::surfaceFootprintReachMeters};
        minimumCornerEast = static_cast<int>(std::floor(minimumChartMeters.x * scale));
        maximumCornerEast = std::min(static_cast<int>(std::ceil(maximumChartMeters.x * scale)),
                                     minimumCornerEast + maximumFootprintCornersPerSide - 1);
        minimumCornerSouth = static_cast<int>(std::floor(minimumChartMeters.y * scale));
        maximumCornerSouth = std::min(static_cast<int>(std::ceil(maximumChartMeters.y * scale)),
                                      minimumCornerSouth + maximumFootprintCornersPerSide - 1);
        if (maximumCornerEast <= minimumCornerEast) {
            maximumCornerEast = minimumCornerEast + 1;
        }
        if (maximumCornerSouth <= minimumCornerSouth) {
            maximumCornerSouth = minimumCornerSouth + 1;
        }

        if (detail::isUniformFlatReferenceRelief(relief)) {
            const double flatElevationMeters =
                static_cast<double>(static_cast<float>(surfaceVoxelColumnElevationMeters(relief.reference)));
            for (int southOffset = 0; southOffset <= maximumCornerSouth - minimumCornerSouth; ++southOffset) {
                for (int eastOffset = 0; eastOffset <= maximumCornerEast - minimumCornerEast; ++eastOffset) {
                    cornerElevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                        flatElevationMeters;
                }
            }
            return;
        }

        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        for (int southOffset = 0; southOffset <= maximumCornerSouth - minimumCornerSouth; ++southOffset) {
            for (int eastOffset = 0; eastOffset <= maximumCornerEast - minimumCornerEast; ++eastOffset) {
                const glm::ivec2 cornerGrid{minimumCornerEast + eastOffset, minimumCornerSouth + southOffset};
                cornerElevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                    detail::sampleContinuousSurfaceCornerMeters(explorer, radiusMeters, relief, cornerGrid,
                                                                triangleHint);
            }
        }
    }

    [[nodiscard]] double evaluateAt(glm::dvec2 chartPositionMeters) const noexcept {
        const double scale = static_cast<double>(surfaceCellsPerMeter);
        const double scaledEast = chartPositionMeters.x * scale;
        const double scaledSouth = chartPositionMeters.y * scale;
        const int cellEast =
            std::clamp(static_cast<int>(std::floor(scaledEast)), minimumCornerEast, maximumCornerEast - 1);
        const int cellSouth =
            std::clamp(static_cast<int>(std::floor(scaledSouth)), minimumCornerSouth, maximumCornerSouth - 1);
        const double fractionEast = std::clamp(scaledEast - static_cast<double>(cellEast), 0.0, 1.0);
        const double fractionSouth = std::clamp(scaledSouth - static_cast<double>(cellSouth), 0.0, 1.0);
        const std::size_t localEast = static_cast<std::size_t>(cellEast - minimumCornerEast);
        const std::size_t localSouth = static_cast<std::size_t>(cellSouth - minimumCornerSouth);
        return detail::interpolateHeightfieldTriangleMeters(
            cornerElevations[localSouth][localEast], cornerElevations[localSouth][localEast + 1U],
            cornerElevations[localSouth + 1U][localEast], cornerElevations[localSouth + 1U][localEast + 1U],
            fractionEast, fractionSouth);
    }
};

template <typename Visitor>
void visitFootprintSamplePoints(const FootprintCornerGrid& grid, glm::dvec2 centerMeters, Visitor visit) noexcept {
    constexpr double spacingMeters = 1.0 / static_cast<double>(surfaceCellsPerMeter);
    constexpr double reachMeters = detail::surfaceFootprintReachMeters;
    constexpr double reachSquaredMeters = reachMeters * reachMeters;
    visit(centerMeters);
    for (int cornerSouth = grid.minimumCornerSouth; cornerSouth <= grid.maximumCornerSouth; ++cornerSouth) {
        for (int cornerEast = grid.minimumCornerEast; cornerEast <= grid.maximumCornerEast; ++cornerEast) {
            const glm::dvec2 cornerMeters = glm::dvec2{cornerEast, cornerSouth} * spacingMeters;
            const glm::dvec2 offsetMeters = cornerMeters - centerMeters;
            if (glm::dot(offsetMeters, offsetMeters) <= reachSquaredMeters) {
                visit(cornerMeters);
            }
        }
    }
    for (const glm::dvec2& unitOffset : readUnitCirclePerimeterOffsets()) {
        visit(centerMeters + reachMeters * unitOffset);
    }
}

} // namespace

namespace detail {

double computeContinuousFootprintMaximumElevationMeters(const SurfaceExplorer& explorer, double radiusMeters,
                                                        const SurfaceRelief& relief,
                                                        double maximumAcceptedElevationMeters) noexcept {
    if (const auto centerArchetype =
            evaluatePlanetaryArchetypeGroundElevationMeters(explorer, radiusMeters, relief, explorer.chartMeters)) {
        double maximumElevationMeters = *centerArchetype <= maximumAcceptedElevationMeters
                                            ? *centerArchetype
                                            : -std::numeric_limits<double>::infinity();
        const double reach = surfaceFootprintReachMeters;
        constexpr std::array<glm::dvec2, 4U> offsets{{{1.0, 0.0}, {-1.0, 0.0}, {0.0, 1.0}, {0.0, -1.0}}};
        for (const glm::dvec2& unitOffset : offsets) {
            if (const auto sample = evaluatePlanetaryArchetypeGroundElevationMeters(
                    explorer, radiusMeters, relief, explorer.chartMeters + unitOffset * reach)) {
                if (*sample <= maximumAcceptedElevationMeters) {
                    maximumElevationMeters = std::max(maximumElevationMeters, *sample);
                }
            }
        }
        return maximumElevationMeters;
    }
    if (!hasValidSurfaceChartInputs(radiusMeters, explorer.chartMeters)) {
        const double elevationMeters =
            evaluateContinuousSurfaceElevationMeters(explorer, radiusMeters, relief, explorer.chartMeters);
        return elevationMeters <= maximumAcceptedElevationMeters ? elevationMeters
                                                                 : -std::numeric_limits<double>::infinity();
    }
    FootprintCornerGrid grid{};
    grid.populate(explorer, radiusMeters, relief);
    double maximumElevationMeters = -std::numeric_limits<double>::infinity();
    visitFootprintSamplePoints(grid, explorer.chartMeters, [&](glm::dvec2 samplePointMeters) noexcept {
        const double elevationMeters = grid.evaluateAt(samplePointMeters);
        if (elevationMeters <= maximumAcceptedElevationMeters) {
            maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
        }
    });
    return maximumElevationMeters;
}

double fitSurfaceFeetElevationMeters(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                                     double requestedMeters, const SurfaceRelief* previous) noexcept {
    if (const auto centerArchetype =
            evaluatePlanetaryArchetypeGroundElevationMeters(explorer, radiusMeters, relief, explorer.chartMeters)) {
        const double footprintMaximum =
            computeContinuousFootprintMaximumElevationMeters(explorer, radiusMeters, relief);
        return std::max(
            {requestedMeters, *centerArchetype, std::isfinite(footprintMaximum) ? footprintMaximum : *centerArchetype});
    }
    if (!hasValidSurfaceChartInputs(radiusMeters, explorer.chartMeters)) {
        const double groundMeters =
            evaluateContinuousSurfaceElevationMeters(explorer, radiusMeters, relief, explorer.chartMeters);
        return std::max(groundMeters, requestedMeters);
    }
    FootprintCornerGrid nextGrid{};
    nextGrid.populate(explorer, radiusMeters, relief);
    double maximumFloorMeters = -std::numeric_limits<double>::infinity();
    visitFootprintSamplePoints(nextGrid, explorer.chartMeters, [&](glm::dvec2 samplePointMeters) noexcept {
        maximumFloorMeters = std::max(maximumFloorMeters, nextGrid.evaluateAt(samplePointMeters));
    });
    if (requestedMeters >= maximumFloorMeters) {
        return requestedMeters;
    }
    if (previous != nullptr) {
        FootprintCornerGrid previousGrid{};
        previousGrid.populate(explorer, radiusMeters, *previous);
        bool blockedByMovedTerrain = false;
        visitFootprintSamplePoints(nextGrid, explorer.chartMeters, [&](glm::dvec2 samplePointMeters) noexcept {
            const double nextElevationMeters = nextGrid.evaluateAt(samplePointMeters);
            if (nextElevationMeters > requestedMeters &&
                std::abs(nextElevationMeters - previousGrid.evaluateAt(samplePointMeters)) >
                    surfacePlayerContactToleranceMeters) {
                blockedByMovedTerrain = true;
            }
        });
        if (!blockedByMovedTerrain) {
            return requestedMeters;
        }
    }
    return maximumFloorMeters;
}

} // namespace detail

SurfaceEyeVerticalBounds computeSurfaceEyeVerticalBounds(const SurfaceExplorer& explorer, double radiusMeters,
                                                         const SurfaceRelief* relief) noexcept {
    const double feetElevationMeters =
        hasActiveAbsoluteFlightElevation(explorer)
            ? explorer.absoluteFlightElevationMeters
            : (readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, relief) + explorer.altitudeMeters);
    const double normalEyeElevationMeters = feetElevationMeters + eyeHeightMeters;
    double minimumEyeElevationMeters = feetElevationMeters + minimumEyeClearanceAboveFloorMeters;
    const double maximumEyeElevationMeters = std::numeric_limits<double>::infinity();
    if (relief != nullptr) {
        const double clampedFloorMeters = detail::computeContinuousFootprintMaximumElevationMeters(
            explorer, radiusMeters, *relief, feetElevationMeters + surfacePlayerSkinMeters);
        if (std::isfinite(clampedFloorMeters)) {
            minimumEyeElevationMeters =
                std::max(minimumEyeElevationMeters, clampedFloorMeters + minimumEyeClearanceAboveFloorMeters);
        }
    }
    const double maximumOffsetMeters =
        std::min(maximumStepSmoothingOffsetMeters, maximumEyeElevationMeters - normalEyeElevationMeters);
    const double minimumOffsetMeters =
        std::min(maximumOffsetMeters,
                 std::max(-maximumTotalVisualEyeDropMeters, minimumEyeElevationMeters - normalEyeElevationMeters));
    return {minimumOffsetMeters, maximumOffsetMeters};
}

double fitSurfaceFootprintMeters(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                                 double feetElevationMeters) noexcept {
    return detail::fitSurfaceFeetElevationMeters(explorer, radiusMeters, relief, feetElevationMeters);
}

bool fitsSurfaceFootprint(const SurfaceExplorer& explorer, double radiusMeters, const SurfaceRelief& relief,
                          double feetElevationMeters) noexcept {
    const double fitted = fitSurfaceFootprintMeters(explorer, radiusMeters, relief, feetElevationMeters);
    return std::abs(fitted - feetElevationMeters) <= surfacePlayerContactToleranceMeters;
}

} // namespace derivean::engine::surfaceExplorer
