#include "planetary-autopsy/PlanetaryMorphometryMetrics.hpp"

#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <unordered_set>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy::detail {
namespace {

[[nodiscard]] std::uint64_t encodeCubeSphereBoxIdentifier(const core::Vector3Double& unitDirection,
                                                          std::uint32_t cellsPerFaceSide) noexcept {
    const double absoluteX = std::abs(unitDirection.coordinateX);
    const double absoluteY = std::abs(unitDirection.coordinateY);
    const double absoluteZ = std::abs(unitDirection.coordinateZ);
    std::uint64_t faceIdentifier = 0U;
    double faceHorizontal = 0.0;
    double faceVertical = 0.0;
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        const double inverseAxis = 1.0 / std::max(absoluteX, 1.0e-12);
        faceIdentifier = unitDirection.coordinateX >= 0.0 ? 0U : 1U;
        faceHorizontal = unitDirection.coordinateZ * inverseAxis;
        faceVertical = unitDirection.coordinateY * inverseAxis;
    } else if (absoluteY >= absoluteX && absoluteY >= absoluteZ) {
        const double inverseAxis = 1.0 / std::max(absoluteY, 1.0e-12);
        faceIdentifier = unitDirection.coordinateY >= 0.0 ? 2U : 3U;
        faceHorizontal = unitDirection.coordinateX * inverseAxis;
        faceVertical = unitDirection.coordinateZ * inverseAxis;
    } else {
        const double inverseAxis = 1.0 / std::max(absoluteZ, 1.0e-12);
        faceIdentifier = unitDirection.coordinateZ >= 0.0 ? 4U : 5U;
        faceHorizontal = unitDirection.coordinateX * inverseAxis;
        faceVertical = unitDirection.coordinateY * inverseAxis;
    }
    const double normalizedHorizontal = std::atan(faceHorizontal) * (2.0 / std::numbers::pi) + 0.5;
    const double normalizedVertical = std::atan(faceVertical) * (2.0 / std::numbers::pi) + 0.5;
    const auto cellHorizontal =
        static_cast<std::uint64_t>(std::clamp(std::floor(normalizedHorizontal * static_cast<double>(cellsPerFaceSide)),
                                              0.0, static_cast<double>(cellsPerFaceSide - 1U)));
    const auto cellVertical =
        static_cast<std::uint64_t>(std::clamp(std::floor(normalizedVertical * static_cast<double>(cellsPerFaceSide)),
                                              0.0, static_cast<double>(cellsPerFaceSide - 1U)));
    return (faceIdentifier << 40U) | (cellHorizontal << 20U) | cellVertical;
}

void fitCoastlineFractalRegression(const std::vector<double>& logInverseScales, const std::vector<double>& logBoxCounts,
                                   ContinentCoastlineMetrics& metricsInOut) noexcept {
    if (logInverseScales.size() < 3U) {
        return;
    }
    double meanLogInverseScale = 0.0;
    double meanLogBoxCount = 0.0;
    for (std::size_t index = 0U; index < logInverseScales.size(); ++index) {
        meanLogInverseScale += logInverseScales[index];
        meanLogBoxCount += logBoxCounts[index];
    }
    const double inverseSampleCount = 1.0 / static_cast<double>(logInverseScales.size());
    meanLogInverseScale *= inverseSampleCount;
    meanLogBoxCount *= inverseSampleCount;
    double covariance = 0.0;
    double varianceLogInverseScale = 0.0;
    double varianceLogBoxCount = 0.0;
    for (std::size_t index = 0U; index < logInverseScales.size(); ++index) {
        const double deltaScale = logInverseScales[index] - meanLogInverseScale;
        const double deltaCount = logBoxCounts[index] - meanLogBoxCount;
        covariance += deltaScale * deltaCount;
        varianceLogInverseScale += deltaScale * deltaScale;
        varianceLogBoxCount += deltaCount * deltaCount;
    }
    if (varianceLogInverseScale > 1.0e-12) {
        metricsInOut.coastlineFractalDimension = covariance / varianceLogInverseScale;
        metricsInOut.coastlineFractalSquaredCorrelation =
            varianceLogBoxCount > 1.0e-12
                ? std::clamp((covariance * covariance) / (varianceLogInverseScale * varianceLogBoxCount), 0.0, 1.0)
                : 0.0;
    }
}

} // namespace

void populateActiveMarginsAndCoastlineFractal(const simulation::planetColumns::PlanetColumns& columns,
                                              const surfaceExplorer::PlanetarySurfaceRelief& relief,
                                              const std::vector<std::uint8_t>& isDryLand,
                                              ContinentCoastlineMetrics& metricsInOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double sphereAreaSquareMeters = 4.0 * std::numbers::pi * grid.planetRadiusMeters * grid.planetRadiusMeters;
    const bool hasConvergence =
        relief.processFields.valid && relief.processFields.deformation.signedConvergencePerSecond.size() == cellCount;

    const auto isCellActiveSubductionZone = [&](std::uint32_t targetCell) noexcept {
        const bool hasSlabPull = columns.slabPullForceNewtonsPerMeter[targetCell] > 5.0e10 ||
                                 columns.slabPullLoadKilogramsPerSquareMeter[targetCell] > 1.0e5;
        const bool hasFlexuralTrench = columns.flexuralDeflectionMeters[targetCell] < -400.0;
        const bool hasActiveConvergence =
            hasConvergence && relief.processFields.deformation.signedConvergencePerSecond[targetCell] > 2.0e-16F;
        return hasSlabPull || hasFlexuralTrench || hasActiveConvergence;
    };

    double totalMarginPerimeterMeters = 0.0;
    double activeMarginPerimeterMeters = 0.0;
    std::vector<core::Vector3Double> shorelinePoints;
    for (const auto& edge : grid.edges) {
        if (edge.firstCellIndex >= cellCount || edge.secondCellIndex >= cellCount ||
            isDryLand[edge.firstCellIndex] == isDryLand[edge.secondCellIndex]) {
            continue;
        }
        const std::uint32_t oceanCell =
            isDryLand[edge.firstCellIndex] == 0U ? edge.firstCellIndex : edge.secondCellIndex;
        const std::uint32_t landCell =
            isDryLand[edge.firstCellIndex] != 0U ? edge.firstCellIndex : edge.secondCellIndex;
        bool edgeIsActiveMargin = isCellActiveSubductionZone(oceanCell) || isCellActiveSubductionZone(landCell);
        if (!edgeIsActiveMargin) {
            const std::uint8_t oceanNeighborCount = grid.cellPolygonVertexCounts[oceanCell];
            for (std::uint8_t slot = 0U; slot < oceanNeighborCount; ++slot) {
                const auto& adjacentEdge = grid.edges[grid.cellIncidentEdgeIndices[oceanCell][slot]];
                const std::uint32_t adjacentCell = adjacentEdge.firstCellIndex == oceanCell
                                                       ? adjacentEdge.secondCellIndex
                                                       : adjacentEdge.firstCellIndex;
                if (adjacentCell < cellCount && isDryLand[adjacentCell] == 0U &&
                    isCellActiveSubductionZone(adjacentCell)) {
                    edgeIsActiveMargin = true;
                    break;
                }
            }
        }
        totalMarginPerimeterMeters += edge.edgeLengthMeters;
        if (edgeIsActiveMargin) {
            activeMarginPerimeterMeters += edge.edgeLengthMeters;
        }

        const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
        const core::Vector3Double midpoint{0.5 * (firstDirection.coordinateX + secondDirection.coordinateX),
                                           0.5 * (firstDirection.coordinateY + secondDirection.coordinateY),
                                           0.5 * (firstDirection.coordinateZ + secondDirection.coordinateZ)};
        const double length =
            std::sqrt(midpoint.coordinateX * midpoint.coordinateX + midpoint.coordinateY * midpoint.coordinateY +
                      midpoint.coordinateZ * midpoint.coordinateZ);
        if (length > 1.0e-12) {
            shorelinePoints.push_back(
                {midpoint.coordinateX / length, midpoint.coordinateY / length, midpoint.coordinateZ / length});
        }
    }
    if (totalMarginPerimeterMeters > 0.0) {
        metricsInOut.activeSubductionMarginFraction = activeMarginPerimeterMeters / totalMarginPerimeterMeters;
        metricsInOut.passiveMarginFraction = 1.0 - metricsInOut.activeSubductionMarginFraction;
    }

    if (shorelinePoints.size() < 16U) {
        return;
    }
    const double cellSpacingMeters = std::sqrt(sphereAreaSquareMeters / static_cast<double>(cellCount));
    const double quarterCircumferenceMeters = 0.5 * std::numbers::pi * grid.planetRadiusMeters;
    const std::array<double, 5U> scaleMultipliers{1.25, 1.85, 2.75, 4.10, 6.10};
    std::vector<double> logInverseScales;
    std::vector<double> logBoxCounts;
    for (const double multiplier : scaleMultipliers) {
        const auto cellsPerFace = static_cast<std::uint32_t>(
            std::clamp(std::round(quarterCircumferenceMeters / (cellSpacingMeters * multiplier)), 4.0, 512.0));
        const double effectiveBoxMeters = quarterCircumferenceMeters / static_cast<double>(cellsPerFace);
        std::unordered_set<std::uint64_t> occupiedBoxes;
        occupiedBoxes.reserve(shorelinePoints.size());
        for (const auto& point : shorelinePoints) {
            occupiedBoxes.insert(encodeCubeSphereBoxIdentifier(point, cellsPerFace));
        }
        if (!occupiedBoxes.empty()) {
            logInverseScales.push_back(std::log(1.0 / effectiveBoxMeters));
            logBoxCounts.push_back(std::log(static_cast<double>(occupiedBoxes.size())));
            const double scaleKilometers = effectiveBoxMeters * 1.0e-3;
            metricsInOut.minimumBoxScaleKilometers =
                metricsInOut.minimumBoxScaleKilometers == 0.0
                    ? scaleKilometers
                    : std::min(metricsInOut.minimumBoxScaleKilometers, scaleKilometers);
            metricsInOut.maximumBoxScaleKilometers = std::max(metricsInOut.maximumBoxScaleKilometers, scaleKilometers);
        }
    }
    fitCoastlineFractalRegression(logInverseScales, logBoxCounts, metricsInOut);
}

} // namespace derivean::engine::test::planetaryAutopsy::detail
