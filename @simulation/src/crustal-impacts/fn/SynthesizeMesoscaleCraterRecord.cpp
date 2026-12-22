#include "crustal-impacts/fn/AccumulateImpactCraterSample.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>

namespace derivean::simulation::crustalImpacts {

double readSimpleCraterRimFraction() noexcept {
    static const double cachedRatio = []() noexcept {
        const auto dimensions =
            computeVolumeConservingCraterDimensions(100.0, earthReferenceSurfaceGravityMetersPerSecondSquared);
        return dimensions.rimHeightMeters / (simpleCraterDepthToDiameterRatio * 100.0);
    }();
    return cachedRatio;
}

std::uint32_t locateNearestVoronoiCellFromHint(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                               const core::Vector3Double& unitDirection,
                                               std::uint32_t hintCellIndex) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U || hintCellIndex >= cellCount) {
        return 0U;
    }
    std::uint32_t currentCell = hintCellIndex;
    double bestDot = core::computeDotProduct(surfaceGrid.cellDirections[currentCell], unitDirection);
    for (std::uint32_t step = 0U; step < 8U; ++step) {
        std::uint32_t improvedCell = currentCell;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor >= cellCount) {
                continue;
            }
            const double neighborDot = core::computeDotProduct(surfaceGrid.cellDirections[neighbor], unitDirection);
            if (neighborDot > bestDot) {
                bestDot = neighborDot;
                improvedCell = neighbor;
            }
        }
        if (improvedCell == currentCell) {
            break;
        }
        currentCell = improvedCell;
    }
    return currentCell;
}

ImpactCraterRecord synthesizeMesoscaleCraterRecord(const core::Vector3Double& centerDirection, double diameterMeters,
                                                   double gravityMetersPerSecondSquared, double burialFillMeters,
                                                   double degradationFraction, std::uint32_t ownerCellIndex,
                                                   double impactAngleRadians, double impactAzimuthRadians,
                                                   std::uint64_t morphologySeed) noexcept {
    const double complexityBlend = computeCraterComplexityBlend(diameterMeters, gravityMetersPerSecondSquared);
    double excavationDepthMeters = 0.0;
    double rimHeightMeters = 0.0;
    double centralUpliftHeightMeters = 0.0;
    if (!(complexityBlend > 0.0)) {
        const double totalDepthMeters = simpleCraterDepthToDiameterRatio * diameterMeters;
        rimHeightMeters = totalDepthMeters * readSimpleCraterRimFraction();
        excavationDepthMeters = totalDepthMeters - rimHeightMeters;
    } else {
        const auto dimensions = computeVolumeConservingCraterDimensions(diameterMeters, gravityMetersPerSecondSquared);
        excavationDepthMeters = dimensions.excavationDepthMeters;
        rimHeightMeters = dimensions.rimHeightMeters;
        centralUpliftHeightMeters = dimensions.centralUpliftHeightMeters;
    }

    return ImpactCraterRecord{
        .centerDirectionX = static_cast<float>(centerDirection.coordinateX),
        .centerDirectionY = static_cast<float>(centerDirection.coordinateY),
        .centerDirectionZ = static_cast<float>(centerDirection.coordinateZ),
        .rimRadiusMeters = static_cast<float>(0.5 * diameterMeters),
        .excavationDepthMeters = static_cast<float>(excavationDepthMeters),
        .rimHeightMeters = static_cast<float>(rimHeightMeters),
        .centralUpliftHeightMeters = static_cast<float>(centralUpliftHeightMeters),
        .burialFillMeters = static_cast<float>(burialFillMeters),
        .degradationFraction = static_cast<float>(degradationFraction),
        .complexityBlend = static_cast<float>(complexityBlend),
        .impactAngleRadians = static_cast<float>(impactAngleRadians),
        .impactAzimuthRadians = static_cast<float>(impactAzimuthRadians),
        .hostCellIndex = ownerCellIndex,
        .morphologySeed = morphologySeed,
    };
}

} // namespace derivean::simulation::crustalImpacts
