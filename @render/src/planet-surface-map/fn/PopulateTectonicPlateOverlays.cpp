#include "planet-surface-map/fn/PopulateTectonicPlateOverlays.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-surface-map/fn/ColorPlanetSurfaceMapLayer.hpp"
#include "planet-surface-map/fn/PopulateNormalizedVelocityArrows.hpp"
#include "planet-surface-map/fn/SurfaceMapPalette.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"
#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

namespace derivean::render::world {
namespace {

[[nodiscard]] std::uint64_t makeOrderedCellPairKey(std::uint32_t firstCell, std::uint32_t secondCell) noexcept {
    const std::uint32_t lowerCell = std::min(firstCell, secondCell);
    const std::uint32_t upperCell = std::max(firstCell, secondCell);
    return (static_cast<std::uint64_t>(lowerCell) << 32U) | static_cast<std::uint64_t>(upperCell);
}

} // namespace

void clearTectonicPlateLayers(PlanetSurfaceMap& surfaceMap) {
    surfaceMap.tectonicPlates = {};
    surfaceMap.lithosphereStress = {};
    surfaceMap.activeTectonicPlateCount = 0U;
    surfaceMap.cellPlateIdentifiers.clear();
    surfaceMap.tectonicPlateVelocitiesMetersPerSecond.clear();
    surfaceMap.tectonicEdgeBoundaryKinds.clear();
    surfaceMap.tectonicEdgeDamages.clear();
}

void attachTectonicPlateLayers(const simulation::secularThermal::SecularThermalPlanetState& secularState,
                               PlanetSurfaceMap& surfaceMap) {
    const auto& plateState = secularState.tectonicPlates;
    if (surfaceMap.grid == nullptr || surfaceMap.grid->totalCellCount == 0U || secularState.grid == nullptr ||
        plateState.cells.empty() || plateState.cells.size() != secularState.grid->totalCellCount ||
        plateState.edges.size() != secularState.grid->edges.size()) {
        clearTectonicPlateLayers(surfaceMap);
        return;
    }

    const auto& targetGrid = *surfaceMap.grid;
    const std::size_t targetCellCount = targetGrid.totalCellCount;
    const std::size_t targetEdgeCount = targetGrid.edges.size();
    constexpr double metersPerSecondToCentimetersPerYear = 100.0 * simulation::chronology::secondsPerJulianYear;

    surfaceMap.activeTectonicPlateCount = plateState.activePlateCount;
    surfaceMap.cellPlateIdentifiers.resize(targetCellCount, 0U);
    surfaceMap.tectonicPlates.values.resize(targetCellCount, 0.0);
    surfaceMap.tectonicPlates.colors.resize(targetCellCount, glm::vec4{0.0f});
    surfaceMap.lithosphereStress.values.resize(targetCellCount, 0.0);
    surfaceMap.tectonicPlateVelocitiesMetersPerSecond.resize(targetCellCount, glm::vec3{0.0f});
    surfaceMap.tectonicEdgeBoundaryKinds.assign(targetEdgeCount,
                                                simulation::tectonicPlates::PlateBoundaryKind::Interior);
    surfaceMap.tectonicEdgeDamages.assign(targetEdgeCount, 0.0f);

    if (surfaceMap.grid.get() == secularState.grid.get()) {
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& cellPlate = plateState.cells[cellIndex];
            surfaceMap.cellPlateIdentifiers[cellIndex] = cellPlate.plateIdentifier;
            surfaceMap.tectonicPlates.values[cellIndex] =
                cellPlate.plateSpeedMetersPerSecond * metersPerSecondToCentimetersPerYear;
            surfaceMap.tectonicPlates.colors[cellIndex] = {tectonicPlateColor(cellPlate.plateIdentifier), 1.0f};
            surfaceMap.lithosphereStress.values[cellIndex] = cellPlate.lithosphereStressPascals * 1.0e-6;
            surfaceMap.tectonicPlateVelocitiesMetersPerSecond[cellIndex] = glm::vec3{
                static_cast<float>(cellPlate.plateVelocityMetersPerSecond.coordinateX),
                static_cast<float>(cellPlate.plateVelocityMetersPerSecond.coordinateY),
                static_cast<float>(cellPlate.plateVelocityMetersPerSecond.coordinateZ),
            };
        }
        for (std::size_t edgeIndex = 0U; edgeIndex < targetEdgeCount; ++edgeIndex) {
            surfaceMap.tectonicEdgeBoundaryKinds[edgeIndex] = plateState.edges[edgeIndex].boundaryKind;
            surfaceMap.tectonicEdgeDamages[edgeIndex] = static_cast<float>(plateState.edges[edgeIndex].damage);
        }
    } else {
        std::unordered_map<std::uint32_t, simulation::math::Vector3Double> angularVelocityByIdentifier;
        for (const auto& record : plateState.plates) {
            angularVelocityByIdentifier.emplace(record.plateIdentifier,
                                                record.eulerPoleAngularVelocityRadiansPerSecond);
        }
        std::unordered_map<std::uint64_t, std::size_t> sourceEdgeIndexByCellPair;
        sourceEdgeIndexByCellPair.reserve(secularState.grid->edges.size());
        for (std::size_t sourceEdgeIndex = 0U; sourceEdgeIndex < secularState.grid->edges.size(); ++sourceEdgeIndex) {
            const auto& sourceEdge = secularState.grid->edges[sourceEdgeIndex];
            sourceEdgeIndexByCellPair.emplace(
                makeOrderedCellPairKey(sourceEdge.firstCellIndex, sourceEdge.secondCellIndex), sourceEdgeIndex);
        }

        std::vector<std::uint32_t> sourceCellByTargetCell(targetCellCount, 0U);
        std::vector<double> cellDamages(targetCellCount, 0.0);
        std::uint32_t hintTriangleIndex = 0U;
        for (std::size_t cellIndex = 0U; cellIndex < targetCellCount; ++cellIndex) {
            const auto& direction = targetGrid.cellDirections[cellIndex];
            const auto location =
                simulation::sphere::locateDelaunayBarycentricWithHint(*secularState.grid, direction, hintTriangleIndex);
            const std::uint32_t nearestSourceCell = location.nearestCellIndex;
            sourceCellByTargetCell[cellIndex] = nearestSourceCell;
            const std::uint32_t plateIdentifier = plateState.cells[nearestSourceCell].plateIdentifier;
            surfaceMap.cellPlateIdentifiers[cellIndex] = plateIdentifier;
            surfaceMap.tectonicPlates.colors[cellIndex] = {tectonicPlateColor(plateIdentifier), 1.0f};

            if (const auto foundVelocity = angularVelocityByIdentifier.find(plateIdentifier);
                foundVelocity != angularVelocityByIdentifier.end()) {
                const auto position = simulation::math::scaleVector(direction, targetGrid.planetRadiusMeters);
                const auto velocity = simulation::math::computeCrossProduct(foundVelocity->second, position);
                surfaceMap.tectonicPlates.values[cellIndex] =
                    simulation::math::computeVectorLength(velocity) * metersPerSecondToCentimetersPerYear;
                surfaceMap.tectonicPlateVelocitiesMetersPerSecond[cellIndex] = glm::vec3{
                    static_cast<float>(velocity.coordinateX),
                    static_cast<float>(velocity.coordinateY),
                    static_cast<float>(velocity.coordinateZ),
                };
            } else {
                surfaceMap.tectonicPlates.values[cellIndex] = 0.0;
                surfaceMap.tectonicPlateVelocitiesMetersPerSecond[cellIndex] = glm::vec3{0.0f};
            }

            double stressMegapascals = 0.0;
            double damage = 0.0;
            for (std::size_t cornerSlot = 0U; cornerSlot < 3U; ++cornerSlot) {
                const auto& sourceCell = plateState.cells[location.vertexCellIndices[cornerSlot]];
                const double weight = location.barycentricWeights[cornerSlot];
                stressMegapascals += weight * (sourceCell.lithosphereStressPascals * 1.0e-6);
                damage += weight * sourceCell.lithosphereDamage;
            }
            surfaceMap.lithosphereStress.values[cellIndex] = stressMegapascals;
            cellDamages[cellIndex] = damage;
        }
        // Project authoritative L=4 fault-edge damages directly onto the L=5 seams separating distinct L=4 cells
        // so isolated ruptured faults keep exact edge damage on both L=4 and L=5 globes without perimeter smearing.
        for (std::size_t edgeIndex = 0U; edgeIndex < targetEdgeCount; ++edgeIndex) {
            const auto& edge = targetGrid.edges[edgeIndex];
            const std::uint32_t sourceFirst = sourceCellByTargetCell[edge.firstCellIndex];
            const std::uint32_t sourceSecond = sourceCellByTargetCell[edge.secondCellIndex];
            if (sourceFirst != sourceSecond) {
                if (const auto sourceEdgeFound =
                        sourceEdgeIndexByCellPair.find(makeOrderedCellPairKey(sourceFirst, sourceSecond));
                    sourceEdgeFound != sourceEdgeIndexByCellPair.end()) {
                    surfaceMap.tectonicEdgeDamages[edgeIndex] =
                        static_cast<float>(plateState.edges[sourceEdgeFound->second].damage);
                } else {
                    surfaceMap.tectonicEdgeDamages[edgeIndex] = static_cast<float>(
                        0.5 * (cellDamages[edge.firstCellIndex] + cellDamages[edge.secondCellIndex]));
                }
            }
            const std::uint32_t firstIdentifier = surfaceMap.cellPlateIdentifiers[edge.firstCellIndex];
            const std::uint32_t secondIdentifier = surfaceMap.cellPlateIdentifiers[edge.secondCellIndex];
            if (firstIdentifier != 0U && secondIdentifier != 0U && firstIdentifier != secondIdentifier) {
                const auto firstFound = angularVelocityByIdentifier.find(firstIdentifier);
                const auto secondFound = angularVelocityByIdentifier.find(secondIdentifier);
                const auto firstVelocity = firstFound != angularVelocityByIdentifier.end()
                                               ? firstFound->second
                                               : simulation::math::Vector3Double{};
                const auto secondVelocity = secondFound != angularVelocityByIdentifier.end()
                                                ? secondFound->second
                                                : simulation::math::Vector3Double{};
                surfaceMap.tectonicEdgeBoundaryKinds[edgeIndex] =
                    simulation::tectonicPlates::evaluatePlateBoundaryEdgeKinematics(targetGrid, edgeIndex,
                                                                                    firstVelocity, secondVelocity)
                        .boundaryKind;
            }
        }
    }

    const auto [minimumSpeed, maximumSpeed] = std::ranges::minmax(surfaceMap.tectonicPlates.values);
    surfaceMap.tectonicPlates.minimum = minimumSpeed;
    surfaceMap.tectonicPlates.maximum = maximumSpeed;
    colorSequentialPlanetSurfaceMapLayer(surfaceMap.lithosphereStress);
}

void populateTectonicPlateOverlays(const simulation::sphere::VoronoiSphereGrid& grid, PlanetSurfaceMap& surfaceMap) {
    const std::size_t edgeCount = grid.edges.size();
    populateNormalizedVelocityArrows(grid.totalCellCount, surfaceMap.tectonicPlateVelocitiesMetersPerSecond,
                                     surfaceMap.tangentVectorsAndStrengths);
    surfaceMap.edgeOverlayColorsAndWeights.assign(edgeCount, glm::vec4{0.0f});
    if (surfaceMap.tectonicEdgeBoundaryKinds.size() != edgeCount) {
        return;
    }
    using enum simulation::tectonicPlates::PlateBoundaryKind;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        switch (surfaceMap.tectonicEdgeBoundaryKinds[edgeIndex]) {
        case Divergent:
            // Spreading ridges / rifts: vivid coral-red.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.25f, 0.18f, 1.85f};
            break;
        case Convergent:
            // Subduction trenches / collision sutures: bright azure-blue.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{0.18f, 0.66f, 1.0f, 1.85f};
            break;
        case Transform:
            // Strike-slip transform faults: bright gold-yellow.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{1.0f, 0.85f, 0.22f, 1.45f};
            break;
        case Stationary:
            // Locked / zero-relative-motion suture between distinct plates: muted slate-gray.
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] = glm::vec4{0.62f, 0.66f, 0.72f, 0.90f};
            break;
        case Interior:
            break;
        }
    }
}

void populateLithosphereStressOverlays(const simulation::sphere::VoronoiSphereGrid& grid,
                                       PlanetSurfaceMap& surfaceMap) {
    const std::size_t edgeCount = grid.edges.size();
    populateNormalizedVelocityArrows(grid.totalCellCount, surfaceMap.mantleHorizontalVelocitiesMetersPerSecond,
                                     surfaceMap.tangentVectorsAndStrengths);
    surfaceMap.edgeOverlayColorsAndWeights.assign(edgeCount, glm::vec4{0.0f});
    if (surfaceMap.tectonicEdgeDamages.size() != edgeCount) {
        return;
    }
    constexpr float minimumVisibleDamage = 0.20f;
    constexpr float ruptureDamage = static_cast<float>(simulation::tectonicPlates::lithosphereRuptureDamageThreshold);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const float damage = surfaceMap.tectonicEdgeDamages[edgeIndex];
        if (damage < minimumVisibleDamage) {
            continue;
        }
        if (damage >= ruptureDamage) {
            const float fraction = std::clamp((damage - ruptureDamage) / (1.0f - ruptureDamage), 0.0f, 1.0f);
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] =
                glm::vec4{1.0f, 0.30f + 0.62f * fraction, 0.22f + 0.66f * fraction, 1.25f + 0.65f * fraction};
        } else {
            const float fraction = (damage - minimumVisibleDamage) / (ruptureDamage - minimumVisibleDamage);
            surfaceMap.edgeOverlayColorsAndWeights[edgeIndex] =
                glm::vec4{1.0f, 0.68f - 0.28f * fraction, 0.16f, 0.65f + 0.50f * fraction};
        }
    }
}

} // namespace derivean::render::world
