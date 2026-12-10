#include "planet-surface-map/fn/PopulateCrustOverlays.hpp"

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/PopulateNormalizedVelocityArrows.hpp"
#include "planet-surface-map/fn/SourceEdgeLookup.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::render::world {
namespace {

constexpr glm::vec3 moltenCrustPlaceholderColor{0.18f, 0.16f, 0.20f};
constexpr double minimumVisibleCrustThicknessKilometers = 1.0e-3;

void colorCrustTypeAndAgeLayers(PlanetSurfaceMap& surfaceMap) {
    const std::size_t cellCount = surfaceMap.crustThickness.values.size();
    surfaceMap.crustType.colors.resize(cellCount, glm::vec4{moltenCrustPlaceholderColor, 1.0f});
    surfaceMap.crustAge.colors.resize(cellCount, glm::vec4{moltenCrustPlaceholderColor, 1.0f});
    if (cellCount == 0U) {
        surfaceMap.crustType.minimum = 0.0;
        surfaceMap.crustType.maximum = 0.0;
        surfaceMap.crustAge.minimum = 0.0;
        surfaceMap.crustAge.maximum = 0.0;
        return;
    }

    surfaceMap.crustType.minimum = 0.0;
    surfaceMap.crustType.maximum = 100.0;
    const auto [minimumAge, maximumAge] = std::ranges::minmax(surfaceMap.crustAge.values);
    surfaceMap.crustAge.minimum = minimumAge;
    surfaceMap.crustAge.maximum = maximumAge;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double thicknessKilometers = surfaceMap.crustThickness.values[cellIndex];
        if (thicknessKilometers < minimumVisibleCrustThicknessKilometers) {
            surfaceMap.crustType.colors[cellIndex] = glm::vec4{moltenCrustPlaceholderColor, 1.0f};
            surfaceMap.crustAge.colors[cellIndex] = glm::vec4{moltenCrustPlaceholderColor, 1.0f};
            continue;
        }
        const double continentalFraction = surfaceMap.crustType.values[cellIndex] * 0.01;
        surfaceMap.crustType.colors[cellIndex] = glm::vec4{crustCompositionColor(continentalFraction), 1.0f};
        const double normalizedAge =
            normalizeLogarithmicCrustAgeFraction(surfaceMap.crustAge.values[cellIndex], surfaceMap.crustAge.maximum);
        surfaceMap.crustAge.colors[cellIndex] = glm::vec4{crustAgeRampColor(normalizedAge), 1.0f};
    }
}

} // namespace

void clearCrustLayers(PlanetSurfaceMap& surfaceMap) {
    surfaceMap.crustType = {};
    surfaceMap.crustThickness = {};
    surfaceMap.crustAge = {};
    surfaceMap.continentalAreaFraction = 0.0;
    surfaceMap.cellIsContinentalCrust.clear();
    surfaceMap.crustEdgeBoundaryRoles.clear();
}

void attachCrustLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                       PlanetSurfaceMap& surfaceMap) {
    const auto& crustState = secularState.crust;
    if (surfaceMap.grid == nullptr || surfaceMap.grid->totalCellCount == 0U || secularState.grid == nullptr ||
        crustState.cells.empty() || crustState.cells.size() != secularState.grid->totalCellCount ||
        crustState.edges.size() != secularState.grid->edges.size()) {
        clearCrustLayers(surfaceMap);
        return;
    }

    const auto& targetGrid = *surfaceMap.grid;
    const std::size_t targetCellCount = targetGrid.totalCellCount;
    const std::size_t targetEdgeCount = targetGrid.edges.size();
    constexpr double secondsToMillionYears = 1.0 / (1.0e6 * simulation::chronology::secondsPerJulianYear);

    surfaceMap.continentalAreaFraction = crustState.continentalAreaFraction;
    surfaceMap.crustType.values.resize(targetCellCount, 0.0);
    surfaceMap.crustThickness.values.resize(targetCellCount, 0.0);
    surfaceMap.crustAge.values.resize(targetCellCount, 0.0);
    surfaceMap.cellIsContinentalCrust.assign(targetCellCount, 0U);
    surfaceMap.crustEdgeBoundaryRoles.assign(targetEdgeCount, simulation::crustEvolution::CrustBoundaryRole::Interior);

    if (surfaceMap.grid.get() == secularState.grid.get()) {
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& cell = crustState.cells[cellIndex];
            surfaceMap.crustType.values[cellIndex] = cell.continentalCrustFraction * 100.0;
            surfaceMap.crustThickness.values[cellIndex] = cell.crustThicknessMeters * 1.0e-3;
            surfaceMap.crustAge.values[cellIndex] = cell.lithosphereAgeSeconds * secondsToMillionYears;
            surfaceMap.cellIsContinentalCrust[cellIndex] =
                simulation::crustEvolution::isContinentalCrustCell(cell) ? 1U : 0U;
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < targetEdgeCount; ++edgeIndex) {
            surfaceMap.crustEdgeBoundaryRoles[edgeIndex] = crustState.edges[edgeIndex].boundaryRole;
        }
    } else {
        const auto sourceEdgeIndexByCellPair = buildSourceEdgeIndexByCellPair(*secularState.grid);

        std::vector<std::uint32_t> sourceCellByTargetCell(targetCellCount, 0U);
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& direction = targetGrid.cellDirections[cellIndex];
            const auto location =
                simulation::sphere::locateDelaunayBarycentricWithHint(*secularState.grid, direction, hintTriangleIndex);
            sourceCellByTargetCell[cellIndex] = location.nearestCellIndex;
            double continentalPercent = 0.0;
            double continentalThicknessMeters = 0.0;
            double thicknessKilometers = 0.0;
            double ageMillionYears = 0.0;
            for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
                const auto& sourceCell = crustState.cells[location.vertexCellIndices[cornerSlot]];
                const double weight = location.barycentricWeights[cornerSlot];
                continentalPercent += weight * (sourceCell.continentalCrustFraction * 100.0);
                continentalThicknessMeters +=
                    weight * simulation::crustEvolution::computeContinentalThicknessMeters(sourceCell);
                thicknessKilometers += weight * (sourceCell.crustThicknessMeters * 1.0e-3);
                ageMillionYears += weight * (sourceCell.lithosphereAgeSeconds * secondsToMillionYears);
            }
            surfaceMap.crustType.values[cellIndex] = continentalPercent;
            surfaceMap.crustThickness.values[cellIndex] = thicknessKilometers;
            surfaceMap.crustAge.values[cellIndex] = ageMillionYears;
            const bool interpolatedContinental =
                continentalThicknessMeters >=
                    simulation::crustEvolution::continentalClassificationMinimumThicknessMeters &&
                continentalPercent >=
                    simulation::crustEvolution::continentalClassificationMinimumFelsicFraction * 100.0;
            surfaceMap.cellIsContinentalCrust[cellIndex] = interpolatedContinental ? 1U : 0U;
        }

        // Project authoritative L=4 crust boundary roles sharply onto the L=5 seams separating distinct L=4 cells.
        for (std::size_t edgeIndex = 0U; edgeIndex < targetEdgeCount; ++edgeIndex) {
            const auto& edge = targetGrid.edges[edgeIndex];
            const std::uint32_t sourceFirst = sourceCellByTargetCell[edge.firstCellIndex];
            const std::uint32_t sourceSecond = sourceCellByTargetCell[edge.secondCellIndex];
            if (sourceFirst == sourceSecond) {
                continue;
            }
            if (const auto sourceEdgeFound =
                    sourceEdgeIndexByCellPair.find(makeOrderedCellPairKey(sourceFirst, sourceSecond));
                sourceEdgeFound != sourceEdgeIndexByCellPair.end()) {
                surfaceMap.crustEdgeBoundaryRoles[edgeIndex] = crustState.edges[sourceEdgeFound->second].boundaryRole;
            }
        }
    }

    colorSequentialPlanetSurfaceMapLayer(surfaceMap.crustThickness);
    colorCrustTypeAndAgeLayers(surfaceMap);
}

void populateCrustOverlays(const simulation::sphere::VoronoiSphereGrid& grid, PlanetSurfaceMap& surfaceMap) {
    const std::size_t edgeCount = grid.edges.size();
    populateNormalizedVelocityArrows(grid.totalCellCount, surfaceMap.tectonicPlateVelocitiesMetersPerSecond,
                                     surfaceMap.tangentVectorsAndStrengths);
    surfaceMap.edgeOverlayColorsAndWeights.assign(edgeCount, glm::vec4{0.0f});
    if (surfaceMap.crustEdgeBoundaryRoles.size() != edgeCount) {
        return;
    }
    using enum simulation::crustEvolution::CrustBoundaryRole;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        switch (surfaceMap.crustEdgeBoundaryRoles[edgeIndex]) {
        case DivergentRidge:
            // Mid-ocean spreading ridge: vivid crimson-red.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.22f, 0.16f, 1.90f};
            break;
        case ContinentalRift:
            // Continental rifting / breakup: bright magenta-pink.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{0.96f, 0.30f, 0.82f, 1.85f};
            break;
        case OceanicSubduction:
            // Oceanic subduction trench: electric cyan-blue.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{0.14f, 0.72f, 1.0f, 1.95f};
            break;
        case ContinentalCollision:
            // Continental collision orogeny: blazing amber-orange.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.56f, 0.10f, 2.05f};
            break;
        case TransformFault:
            // Strike-slip transform fault: bright gold-yellow.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.86f, 0.22f, 1.45f};
            break;
        case StationarySuture:
            // Locked suture: muted slate-gray.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{0.62f, 0.66f, 0.72f, 0.90f};
            break;
        case Interior:
            break;
        }
    }
}

} // namespace derivean::render::world
