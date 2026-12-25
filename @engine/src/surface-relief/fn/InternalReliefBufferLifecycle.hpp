#pragma once

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer::detail {

inline void allocateAuthoritativeReliefCellBuffers(PlanetarySurfaceRelief& relief, std::uint32_t count) {
    relief.cellElevationsMeters.resize(count, 0.0);
    relief.cellColumns.resize(count);
    relief.cellSurfaceTemperaturesKelvin.resize(count, 0.0f);
    relief.hydrosphere.cellWaterDepthMeters.resize(count, 0.0f);
    relief.hydrosphere.cellWaterSurfaceElevationMeters.resize(count, 0.0);
    relief.hydrosphere.cellSurfaceIceFraction.resize(count, 0.0f);
    relief.hydrosphere.cellSeaIceThicknessMeters.resize(count, 0.0f);
    relief.cellPlasticDamages.resize(count, 0.0f);
    relief.cellSlopeMagnitudes.resize(count, 0.0f);
    relief.cellMatteAlbedoRgb.resize(count);
    relief.cellMobileFluidDepthMeters.resize(count, 0.0f);
    relief.cellLiquidMassFractions.resize(count, 0.0f);
    relief.cellSolidusTemperaturesKelvin.resize(count, 0.0f);
    relief.cellLiquidusTemperaturesKelvin.resize(count, 0.0f);
    relief.cellHasNearbyMoltenFluid.resize(count, 0U);
    relief.cellSolidifiedBasaltCrustWeight.resize(count, 0.0f);
}

inline void finalizeAuthoritativeReliefConditionalBuffers(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::uint32_t count, std::size_t chunkSize,
                                                          core::WorkQueue* workQueue, bool anyMolten,
                                                          bool anyPartialMelt, bool anySurfaceWater, bool anySeaIce,
                                                          PlanetarySurfaceRelief& relief) {
    if (anyMolten && grid.cellNeighborIndices.size() == count && grid.cellPolygonVertexCounts.size() == count) {
        std::vector<std::uint8_t> expandedMolten = relief.cellHasNearbyMoltenFluid;
        simulation::planetColumns::dispatchDeterministicChunks(
            count, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    if (relief.cellHasNearbyMoltenFluid[columnIndex] != 0U) {
                        continue;
                    }
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
                        if (neighborIndex < count && relief.cellHasNearbyMoltenFluid[neighborIndex] != 0U) {
                            expandedMolten[columnIndex] = 1U;
                            break;
                        }
                    }
                }
            });
        relief.cellHasNearbyMoltenFluid = std::move(expandedMolten);
    } else if (!anyMolten) {
        relief.cellMobileFluidDepthMeters.clear();
        relief.cellSolidusTemperaturesKelvin.clear();
        relief.cellLiquidusTemperaturesKelvin.clear();
        relief.cellHasNearbyMoltenFluid.clear();
        if (!anyPartialMelt) {
            relief.cellLiquidMassFractions.clear();
        }
    }
    if (!relief.hasSolidifiedBasaltCrust) {
        relief.cellSolidifiedBasaltCrustWeight.clear();
    }
    if (!anySurfaceWater) {
        relief.hydrosphere.cellWaterDepthMeters.clear();
        relief.hydrosphere.cellWaterSurfaceElevationMeters.clear();
    }
    if (!anySeaIce) {
        relief.hydrosphere.cellSurfaceIceFraction.clear();
        relief.hydrosphere.cellSeaIceThicknessMeters.clear();
    }
}

} // namespace derivean::engine::surfaceExplorer::detail
