#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>

namespace derivean::application::test {

[[nodiscard]] inline render::world::PlanetSurfaceMap buildIndexEncodedGlobeMap(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid, std::uint64_t visualRevision) {
    render::world::PlanetSurfaceMap map{};
    map.grid = std::move(grid);
    map.visualRevision = visualRevision;
    const std::size_t cellCount = map.grid->totalCellCount;
    map.emissionColors.assign(cellCount, glm::vec4{0.0f, 0.0f, 0.0f, 1.0f});
    map.temperature.values.assign(cellCount, 0.0);
    map.temperature.colors.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        map.temperature.colors[cellIndex] = glm::vec4{
            static_cast<float>(cellIndex & 0xFFU) / 255.0f,
            static_cast<float>((cellIndex >> 8U) & 0xFFU) / 255.0f,
            static_cast<float>((cellIndex >> 16U) & 0xFFU) / 255.0f,
            1.0f,
        };
    }
    map.tangentVectorsAndStrengths.assign(cellCount, glm::vec4{0.0f});
    map.edgeOverlayColorsAndWeights.assign(map.grid->edges.size(), glm::vec4{0.0f});
    return map;
}

[[nodiscard]] inline bool isDirectionInteriorToVoronoiCell(const simulation::sphere::VoronoiSphereGrid& grid,
                                                           const simulation::math::Vector3Double& direction,
                                                           std::uint32_t cellIndex) noexcept {
    const auto& center = grid.cellDirections[cellIndex];
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        const auto bisector = simulation::math::subtractVectors(center, grid.cellDirections[neighborIndex]);
        const double bisectorLength = simulation::math::computeVectorLength(bisector);
        if (bisectorLength <= 0.0) {
            continue;
        }
        const double signedSineDistance = simulation::math::computeDotProduct(direction, bisector) / bisectorLength;
        if (signedSineDistance < 2.0e-3) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyProjectedMapAndGradientContracts(
    const std::shared_ptr<const simulation::sphere::VoronoiSphereGrid>& standardGrid,
    const std::shared_ptr<const simulation::sphere::VoronoiSphereGrid>& highDetailGrid,
    render::world::PlanetSurfaceMap& nativeStandardOut, render::world::PlanetSurfaceMap& projectedHighDetailOut) {
    const auto secularState = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::standardPlanetarySubdivisionLevel}, standardGrid);

    const auto started = std::chrono::steady_clock::now();
    nativeStandardOut = render::world::buildPlanetSurfaceMap(
        standardGrid, secularState, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, 100U);
    projectedHighDetailOut = render::world::buildPlanetSurfaceMap(
        highDetailGrid, secularState, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, 101U);
    const double projectionMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();

    const bool interpolationFlagsValid =
        !nativeStandardOut.secularLayersInterpolated && projectedHighDetailOut.secularLayersInterpolated &&
        nativeStandardOut.grid.get() == standardGrid.get() && projectedHighDetailOut.grid.get() == highDetailGrid.get();

    std::size_t activeGradientVectors = 0U;
    std::size_t alignedGradientVectors = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < standardGrid->totalCellCount; ++cellIndex) {
        const glm::vec4 vector = nativeStandardOut.tangentVectorsAndStrengths[cellIndex];
        if (vector.w <= 0.0f) {
            continue;
        }
        ++activeGradientVectors;
        const simulation::math::Vector3Double gradientDirection{vector.x, vector.y, vector.z};
        double hottestNeighborDifference = 0.0;
        double weightedAlignment = 0.0;
        const std::uint8_t neighborCount = standardGrid->cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = standardGrid->cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = standardGrid->edges[edgeIndex];
            const bool isFirst = edge.firstCellIndex == cellIndex;
            const std::uint32_t neighborIndex = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const auto& outward = isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            const double temperatureDrop =
                nativeStandardOut.temperature.values[cellIndex] - nativeStandardOut.temperature.values[neighborIndex];
            hottestNeighborDifference += std::abs(temperatureDrop);
            weightedAlignment += temperatureDrop * simulation::math::computeDotProduct(gradientDirection, outward);
        }
        if (hottestNeighborDifference > 0.0 && weightedAlignment > 0.0) {
            ++alignedGradientVectors;
        }
    }
    std::size_t activeOverlayEdges = 0U;
    for (const glm::vec4& edgeStyle : nativeStandardOut.edgeOverlayColorsAndWeights) {
        if (edgeStyle.w > 0.0f) {
            ++activeOverlayEdges;
        }
    }

    const bool passed = interpolationFlagsValid && activeGradientVectors > 500U &&
                        alignedGradientVectors == activeGradientVectors && activeOverlayEdges > 50U;
    std::printf("[voronoi-globe-projection] flags=%d vectors=%zu/%zu edges=%zu build+project=%.2f ms (%s)\n",
                interpolationFlagsValid, alignedGradientVectors, activeGradientVectors, activeOverlayEdges,
                projectionMilliseconds, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] inline render::world::PlanetSurfaceMap buildSyntheticSingleCellOverlayMap(
    std::shared_ptr<const simulation::sphere::VoronoiSphereGrid> grid, std::uint64_t visualRevision) {
    render::world::PlanetSurfaceMap overlayMap{};
    overlayMap.grid = std::move(grid);
    overlayMap.visualRevision = visualRevision;
    overlayMap.emissionColors.assign(overlayMap.grid->totalCellCount, glm::vec4{0.0f, 0.0f, 0.0f, 1.0f});
    overlayMap.temperature.values.assign(overlayMap.grid->totalCellCount, 280.0);
    overlayMap.temperature.colors.assign(overlayMap.grid->totalCellCount, glm::vec4{0.12f, 0.16f, 0.24f, 1.0f});
    overlayMap.tangentVectorsAndStrengths.assign(overlayMap.grid->totalCellCount, glm::vec4{0.0f});
    overlayMap.edgeOverlayColorsAndWeights.assign(overlayMap.grid->edges.size(), glm::vec4{0.0f});
    const auto& focusEast = overlayMap.grid->cellEastTangents[0U];
    overlayMap.tangentVectorsAndStrengths[0U] =
        glm::vec4{static_cast<float>(focusEast.coordinateX), static_cast<float>(focusEast.coordinateY),
                  static_cast<float>(focusEast.coordinateZ), 1.0f};
    for (std::uint8_t slot = 0U; slot < overlayMap.grid->cellPolygonVertexCounts[0U]; ++slot) {
        overlayMap.edgeOverlayColorsAndWeights[overlayMap.grid->cellIncidentEdgeIndices[0U][slot]] =
            glm::vec4{1.0f, 0.80f, 0.20f, 1.5f};
    }
    return overlayMap;
}

} // namespace derivean::application::test
