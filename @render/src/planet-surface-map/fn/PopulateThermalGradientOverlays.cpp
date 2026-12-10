#include "planet-surface-map/fn/PopulateThermalGradientOverlays.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::render::world {

void populateThermalGradientOverlays(const simulation::sphere::VoronoiSphereGrid& grid,
                                     std::span<const double> surfaceTemperaturesKelvin, PlanetSurfaceMap& surfaceMap) {
    const std::size_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    surfaceMap.tangentVectorsAndStrengths.assign(cellCount, glm::vec4{0.0f});
    surfaceMap.edgeOverlayColorsAndWeights.assign(edgeCount, glm::vec4{0.0f});
    if (cellCount == 0U || surfaceTemperaturesKelvin.size() != cellCount) {
        return;
    }

    const auto [minimumTemperature, maximumTemperature] = std::ranges::minmax(surfaceTemperaturesKelvin);
    const double temperatureSpan = maximumTemperature - minimumTemperature;
    if (temperatureSpan <= 1.0e-9) {
        return;
    }

    double areaWeightedTemperatureSum = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        areaWeightedTemperatureSum += surfaceTemperaturesKelvin[cellIndex] * grid.cellAreasSquareMeters[cellIndex];
    }
    const double meanTemperatureKelvin = grid.totalSurfaceAreaSquareMeters > 0.0
                                             ? areaWeightedTemperatureSum / grid.totalSurfaceAreaSquareMeters
                                             : 0.5 * (minimumTemperature + maximumTemperature);

    // Discrete Gauss-theorem negative surface temperature gradient (K/m) on orthogonal
    // Voronoi-Delaunay cells (Ringler et al. 2010):
    // -grad_S(T)_i = (1 / (2 * A_i)) * sum_{e=(i,j)} L_e * (T_i - T_j) * outwardTangent_{i->j}.
    std::vector<simulation::math::Vector3Double> negativeGradientVectors(
        cellCount, simulation::math::Vector3Double{0.0, 0.0, 0.0});
    double maximumGradientMagnitude = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        simulation::math::Vector3Double accumulatedGradient{0.0, 0.0, 0.0};
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirstCell = edge.firstCellIndex == cellIndex;
            const std::uint32_t neighborCellIndex = isFirstCell ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& outwardTangent = isFirstCell ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double temperatureDrop =
                surfaceTemperaturesKelvin[cellIndex] - surfaceTemperaturesKelvin[neighborCellIndex];
            accumulatedGradient = simulation::math::addVectors(
                accumulatedGradient,
                simulation::math::scaleVector(outwardTangent, edge.edgeLengthMeters * temperatureDrop));
        }
        const double inverseDoubleArea = 0.5 * grid.cellInverseAreasPerSquareMeter[cellIndex];
        const auto rawGradient = simulation::math::scaleVector(accumulatedGradient, inverseDoubleArea);
        const auto tangentGradient =
            simulation::math::projectOntoTangentPlane(rawGradient, grid.cellDirections[cellIndex]);
        negativeGradientVectors[cellIndex] = tangentGradient;
        maximumGradientMagnitude =
            std::max(maximumGradientMagnitude, simulation::math::computeVectorLength(tangentGradient));
    }

    if (maximumGradientMagnitude > 1.0e-18) {
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double magnitude = simulation::math::computeVectorLength(negativeGradientVectors[cellIndex]);
            const double normalizedStrength = magnitude / maximumGradientMagnitude;
            if (normalizedStrength < 0.05) {
                continue;
            }
            const auto unitTangent = simulation::math::scaleVector(negativeGradientVectors[cellIndex], 1.0 / magnitude);
            surfaceMap.tangentVectorsAndStrengths[cellIndex] = glm::vec4{
                static_cast<float>(unitTangent.coordinateX),
                static_cast<float>(unitTangent.coordinateY),
                static_cast<float>(unitTangent.coordinateZ),
                static_cast<float>(std::clamp(normalizedStrength, 0.0, 1.0)),
            };
        }
    }

    // Highlight Voronoi edges crossing the planetary mean isotherm and steep thermal boundaries.
    double maximumEdgeGradient = 0.0;
    for (const auto& edge : grid.edges) {
        const double difference =
            std::abs(surfaceTemperaturesKelvin[edge.firstCellIndex] - surfaceTemperaturesKelvin[edge.secondCellIndex]);
        const double gradient = edge.centerDistanceMeters > 0.0 ? difference / edge.centerDistanceMeters : 0.0;
        maximumEdgeGradient = std::max(maximumEdgeGradient, gradient);
    }

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double firstTemperature = surfaceTemperaturesKelvin[edge.firstCellIndex];
        const double secondTemperature = surfaceTemperaturesKelvin[edge.secondCellIndex];
        const double firstOffset = firstTemperature - meanTemperatureKelvin;
        const double secondOffset = secondTemperature - meanTemperatureKelvin;
        const bool crossesMeanIsotherm =
            (firstOffset > 0.0 && secondOffset <= 0.0) || (firstOffset <= 0.0 && secondOffset > 0.0);
        if (crossesMeanIsotherm) {
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.78f, 0.24f, 1.45f};
            continue;
        }
        if (maximumEdgeGradient > 1.0e-18 && edge.centerDistanceMeters > 0.0) {
            const double normalizedGradient =
                (std::abs(firstTemperature - secondTemperature) / edge.centerDistanceMeters) / maximumEdgeGradient;
            if (normalizedGradient >= 0.72) {
                const float strength = static_cast<float>(std::clamp((normalizedGradient - 0.72) / 0.28, 0.0, 1.0));
                surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{
                    0.26f + 0.34f * strength,
                    0.82f + 0.14f * strength,
                    0.98f,
                    0.85f + 0.55f * strength,
                };
            }
        }
    }
}

} // namespace derivean::render::world
