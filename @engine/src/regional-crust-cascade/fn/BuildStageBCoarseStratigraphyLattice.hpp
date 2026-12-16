#pragma once

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/ReadRegionalCrustSourceCell.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-crust-cascade/schema/RegionalCrustSourceView.hpp"
#include "regional-crust-cascade/schema/RegionalCrustTileKey.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::engine::regionalCrustCascade {

inline constexpr std::uint32_t coarseStratigraphyStride = 16U;
inline constexpr std::uint32_t coarseLatticeCount = 21U;

struct CoarseStratigraphyNode {
    float horizonElevationMeters = 0.0f;
    float fluidDensityKilogramsPerCubicMeter = 2'950.0f;
    float fluidViscosityPascalSeconds = 100.0f;
    float rockCohesionPascals = 20.0e6f;
    float solidusKelvin = 1'320.0f;
    float liquidusKelvin = 1'520.0f;
    float ambientSkinKelvin = 280.0f;
    float thermalEmissivity = 0.92f;
    std::array<float, 3U> upperLayerThicknessesMeters{};
    std::array<float, surfaceExplorer::surfaceStratigraphyLayerCount> layerCompetence{};
};

struct StageBCoarseStratigraphyLattice {
    std::array<CoarseStratigraphyNode, coarseLatticeCount * coarseLatticeCount> nodes{};
    std::array<std::uint32_t, regionalTileTotalSideCells> bracketIndex{};
    std::array<float, regionalTileTotalSideCells> bracketFraction{};
    std::vector<std::uint32_t> touchedVoronoiCells;
};

// Phase-aligned 256 m lattice indices {0, 8, 24, 40, ..., 280, 296, 303}: because halo=24 and core=256 are congruent
// modulo 16 (24 % 16 == 8 == 280 % 16), adjacent Stage B tiles evaluate identical world-fixed lattice coordinates.
[[nodiscard]] constexpr std::array<std::uint32_t, coarseLatticeCount> buildAlignedCoarseIndices() noexcept {
    std::array<std::uint32_t, coarseLatticeCount> indices{};
    indices[0U] = 0U;
    for (std::uint32_t slot = 1U; slot < coarseLatticeCount - 1U; ++slot) {
        indices[slot] = 8U + (slot - 1U) * coarseStratigraphyStride;
    }
    indices[coarseLatticeCount - 1U] = regionalTileTotalSideCells - 1U;
    return indices;
}

[[nodiscard]] inline StageBCoarseStratigraphyLattice buildStageBCoarseStratigraphyLattice(
    const RegionalCrustSourceView& sourceView, const RegionalCrustTileKey& tileKey,
    const TileAxisTangents& axisTangents, double coordinateStep, bool needVoronoiLookupForCraters) {
    StageBCoarseStratigraphyLattice lattice{};
    constexpr auto coarseIndices = buildAlignedCoarseIndices();
    const auto& surfaceGrid = *sourceView.surfaceGrid;

    if (sourceView.hasStratigraphy || needVoronoiLookupForCraters) {
        const simulation::crustalSurface::SpeciesPropertyLookup ownedSpeciesLookup =
            sourceView.speciesLookup != nullptr ? *sourceView.speciesLookup
                                                : simulation::crustalSurface::buildSpeciesPropertyLookup(
                                                      simulation::thermodynamics::defaultComponentLaws());
        std::vector<std::pair<std::uint32_t, ExtractedSourceCellFields>> cellCache;
        cellCache.reserve(12U);
        const auto readCachedCell = [&](std::uint32_t cellIndex) -> const ExtractedSourceCellFields& {
            for (const auto& entry : cellCache) {
                if (entry.first == cellIndex) {
                    return entry.second;
                }
            }
            cellCache.emplace_back(cellIndex, readRegionalCrustSourceCell(sourceView, ownedSpeciesLookup, cellIndex));
            return cellCache.back().second;
        };

        std::uint32_t triangleHint = std::numeric_limits<std::uint32_t>::max();
        for (std::uint32_t latticeRow = 0U; latticeRow < coarseLatticeCount; ++latticeRow) {
            const std::uint32_t row = coarseIndices[latticeRow];
            for (std::uint32_t latticeCol = 0U; latticeCol < coarseLatticeCount; ++latticeCol) {
                const std::uint32_t column = coarseIndices[latticeCol];
                const auto geometry = computeCubeSphereCellGeometryFromTangents(
                    tileKey.faceIndex, axisTangents.tangentU[column], axisTangents.derivativeU[column],
                    axisTangents.tangentV[row], axisTangents.derivativeV[row], coordinateStep,
                    sourceView.planetRadiusMeters);
                const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                    surfaceGrid, geometry.unitDirection, triangleHint);
                const auto& first = readCachedCell(location.vertexCellIndices[0U]);
                const auto& second = readCachedCell(location.vertexCellIndices[1U]);
                const auto& third = readCachedCell(location.vertexCellIndices[2U]);
                auto& node = lattice.nodes[static_cast<std::size_t>(latticeRow) * coarseLatticeCount + latticeCol];
                const float weightFirst = static_cast<float>(location.barycentricWeights[0U]);
                const float weightSecond = static_cast<float>(location.barycentricWeights[1U]);
                const float weightThird = static_cast<float>(location.barycentricWeights[2U]);
                node.fluidDensityKilogramsPerCubicMeter =
                    weightFirst * first.surfaceFluidDensityKilogramsPerCubicMeter +
                    weightSecond * second.surfaceFluidDensityKilogramsPerCubicMeter +
                    weightThird * third.surfaceFluidDensityKilogramsPerCubicMeter;
                node.fluidViscosityPascalSeconds = weightFirst * first.surfaceFluidViscosityPascalSeconds +
                                                   weightSecond * second.surfaceFluidViscosityPascalSeconds +
                                                   weightThird * third.surfaceFluidViscosityPascalSeconds;
                node.rockCohesionPascals = weightFirst * first.surfaceRockCohesionPascals +
                                           weightSecond * second.surfaceRockCohesionPascals +
                                           weightThird * third.surfaceRockCohesionPascals;
                node.solidusKelvin = weightFirst * first.surfaceSolidusKelvin +
                                     weightSecond * second.surfaceSolidusKelvin +
                                     weightThird * third.surfaceSolidusKelvin;
                node.liquidusKelvin = weightFirst * first.surfaceLiquidusKelvin +
                                      weightSecond * second.surfaceLiquidusKelvin +
                                      weightThird * third.surfaceLiquidusKelvin;
                node.thermalEmissivity = weightFirst * first.surfaceThermalEmissivity +
                                         weightSecond * second.surfaceThermalEmissivity +
                                         weightThird * third.surfaceThermalEmissivity;
                const float skinA = first.skinTemperatureKelvin > 50.0f ? first.skinTemperatureKelvin : 280.0f;
                const float skinB = second.skinTemperatureKelvin > 50.0f ? second.skinTemperatureKelvin : 280.0f;
                const float skinC = third.skinTemperatureKelvin > 50.0f ? third.skinTemperatureKelvin : 280.0f;
                node.ambientSkinKelvin =
                    std::clamp(weightFirst * skinA + weightSecond * skinB + weightThird * skinC, 50.0f, 900.0f);
                if (!sourceView.hasStratigraphy) {
                    continue;
                }
                node.horizonElevationMeters =
                    static_cast<float>(location.barycentricWeights[0U] * first.horizonElevationMeters +
                                       location.barycentricWeights[1U] * second.horizonElevationMeters +
                                       location.barycentricWeights[2U] * third.horizonElevationMeters);
                for (std::size_t slot = 0U; slot < 3U; ++slot) {
                    node.upperLayerThicknessesMeters[slot] =
                        weightFirst * first.stratigraphy.upperLayerThicknessesMeters[slot] +
                        weightSecond * second.stratigraphy.upperLayerThicknessesMeters[slot] +
                        weightThird * third.stratigraphy.upperLayerThicknessesMeters[slot];
                }
                for (std::size_t slot = 0U; slot < surfaceExplorer::surfaceStratigraphyLayerCount; ++slot) {
                    node.layerCompetence[slot] = weightFirst * first.stratigraphy.layerCompetence[slot] +
                                                 weightSecond * second.stratigraphy.layerCompetence[slot] +
                                                 weightThird * third.stratigraphy.layerCompetence[slot];
                }
            }
        }
        lattice.touchedVoronoiCells.reserve(cellCache.size());
        for (const auto& entry : cellCache) {
            lattice.touchedVoronoiCells.push_back(entry.first);
        }
        std::sort(lattice.touchedVoronoiCells.begin(), lattice.touchedVoronoiCells.end());
    }

    std::uint32_t currentBracket = 0U;
    for (std::uint32_t index = 0U; index < regionalTileTotalSideCells; ++index) {
        while (currentBracket + 2U < coarseLatticeCount && index >= coarseIndices[currentBracket + 1U]) {
            ++currentBracket;
        }
        lattice.bracketIndex[index] = currentBracket;
        const float span = static_cast<float>(coarseIndices[currentBracket + 1U] - coarseIndices[currentBracket]);
        lattice.bracketFraction[index] =
            span > 0.0f ? std::clamp(static_cast<float>(index - coarseIndices[currentBracket]) / span, 0.0f, 1.0f)
                        : 0.0f;
    }
    return lattice;
}

} // namespace derivean::engine::regionalCrustCascade
