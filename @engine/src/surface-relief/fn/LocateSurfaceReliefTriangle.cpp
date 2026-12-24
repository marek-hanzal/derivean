#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"

#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <array>
#include <cstddef>

namespace derivean::engine::surfaceExplorer {
namespace {

void populateLocatedMoltenSurfaceFields(const PlanetarySurfaceRelief& relief,
                                        const std::array<std::uint32_t, 3U>& vertices,
                                        const std::array<double, 3U>& weights,
                                        LocatedPlanetaryDelaunayTriangle& located) noexcept {
    if (!relief.hasAuthoritativeMoltenSurface) {
        return;
    }
    const std::uint32_t firstVertexIndex = vertices[0U];
    const std::uint32_t secondVertexIndex = vertices[1U];
    const std::uint32_t thirdVertexIndex = vertices[2U];
    const double firstWeight = weights[0U];
    const double secondWeight = weights[1U];
    const double thirdWeight = weights[2U];
    located.mobileFluidDepthMeters =
        static_cast<float>(firstWeight * static_cast<double>(relief.cellMobileFluidDepthMeters[firstVertexIndex]) +
                           secondWeight * static_cast<double>(relief.cellMobileFluidDepthMeters[secondVertexIndex]) +
                           thirdWeight * static_cast<double>(relief.cellMobileFluidDepthMeters[thirdVertexIndex]));
    located.liquidMassFraction = static_cast<float>(
        std::clamp(firstWeight * static_cast<double>(relief.cellLiquidMassFractions[firstVertexIndex]) +
                       secondWeight * static_cast<double>(relief.cellLiquidMassFractions[secondVertexIndex]) +
                       thirdWeight * static_cast<double>(relief.cellLiquidMassFractions[thirdVertexIndex]),
                   0.0, 1.0));
    located.hasNearbyMoltenFluid = relief.cellHasNearbyMoltenFluid[firstVertexIndex] != 0U ||
                                   relief.cellHasNearbyMoltenFluid[secondVertexIndex] != 0U ||
                                   relief.cellHasNearbyMoltenFluid[thirdVertexIndex] != 0U;
    double validWeightSum = 0.0;
    double solidusSum = 0.0;
    double liquidusSum = 0.0;
    double percolationSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t vertex = vertices[corner];
        const double weight = weights[corner];
        const float vertexSolidus = relief.cellSolidusTemperaturesKelvin[vertex];
        const float vertexLiquidus = relief.cellLiquidusTemperaturesKelvin[vertex];
        if (weight > 0.0 && vertexSolidus > 0.0f && vertexLiquidus > vertexSolidus) {
            solidusSum += weight * static_cast<double>(vertexSolidus);
            liquidusSum += weight * static_cast<double>(vertexLiquidus);
            percolationSum += weight * static_cast<double>(relief.cellMeltPercolationThresholds[vertex]);
            validWeightSum += weight;
        }
    }
    if (validWeightSum > 1.0e-6) {
        located.solidusTemperatureKelvin = static_cast<float>(solidusSum / validWeightSum);
        located.liquidusTemperatureKelvin = static_cast<float>(liquidusSum / validWeightSum);
        located.meltPercolationThreshold = static_cast<float>(std::clamp(percolationSum / validWeightSum, 0.05, 0.95));
    }
}

} // namespace

LocatedPlanetaryDelaunayTriangle locatePlanetaryDelaunayTriangleWithHint(
    const PlanetarySurfaceRelief& relief, glm::dvec3 surfaceDirection, std::uint32_t& hintTriangleIndex,
    bool elevationOnly, const SingleDelaunayTriangleRegion* singleTriangleRegion) noexcept {
    LocatedPlanetaryDelaunayTriangle located{};
    located.direction = {surfaceDirection.x, surfaceDirection.y, surfaceDirection.z};
    if (singleTriangleRegion != nullptr && singleTriangleRegion->valid) {
        const double signedVolumeZero =
            core::computeDotProduct(located.direction, singleTriangleRegion->edgeNormalZero);
        const double signedVolumeOne = core::computeDotProduct(located.direction, singleTriangleRegion->edgeNormalOne);
        const double signedVolumeTwo = core::computeDotProduct(located.direction, singleTriangleRegion->edgeNormalTwo);
        if (signedVolumeZero >= -1.0e-13 && signedVolumeOne >= -1.0e-13 && signedVolumeTwo >= -1.0e-13) {
            const double clampedWeightZero = std::max(0.0, signedVolumeOne);
            const double clampedWeightOne = std::max(0.0, signedVolumeTwo);
            const double clampedWeightTwo = std::max(0.0, signedVolumeZero);
            const double weightSum = clampedWeightZero + clampedWeightOne + clampedWeightTwo;
            const double inverseWeightSum = (weightSum > 1.0e-18) ? (1.0 / weightSum) : 1.0;
            const double firstWeight = clampedWeightZero * inverseWeightSum;
            const double secondWeight = clampedWeightOne * inverseWeightSum;
            const double thirdWeight = clampedWeightTwo * inverseWeightSum;
            located.nearestCellIndex = singleTriangleRegion->nearestCellIndex;
            located.triangleIndex = singleTriangleRegion->triangleIndex;
            located.vertexCellIndices = singleTriangleRegion->vertexCellIndices;
            located.barycentricWeights = {firstWeight, secondWeight, thirdWeight};
            located.vertexElevations = singleTriangleRegion->vertexElevations;
            if (!elevationOnly) {
                located.vertexDamages = singleTriangleRegion->vertexDamages;
                located.vertexHorizons = singleTriangleRegion->vertexHorizons;
                located.vertexSlopes = singleTriangleRegion->vertexSlopes;
                located.vertexStratigraphy = singleTriangleRegion->vertexStratigraphy;
                if (singleTriangleRegion->hasMatteAlbedos) {
                    located.fallbackAlbedo =
                        static_cast<float>(firstWeight) * singleTriangleRegion->vertexMatteAlbedoRgb[0U] +
                        static_cast<float>(secondWeight) * singleTriangleRegion->vertexMatteAlbedoRgb[1U] +
                        static_cast<float>(thirdWeight) * singleTriangleRegion->vertexMatteAlbedoRgb[2U];
                }
                if (singleTriangleRegion->hasProcessSamples) {
                    located.processSample = interpolateSurfaceProcessCornerSamples(
                        singleTriangleRegion->vertexProcessSamples, located.barycentricWeights);
                    located.hasProcessSample = true;
                }
            }
            if (singleTriangleRegion->hasTemperatures) {
                located.surfaceTemperatureKelvin =
                    static_cast<float>(firstWeight * singleTriangleRegion->vertexTemperaturesKelvin[0U] +
                                       secondWeight * singleTriangleRegion->vertexTemperaturesKelvin[1U] +
                                       thirdWeight * singleTriangleRegion->vertexTemperaturesKelvin[2U]);
            }
            populateLocatedMoltenSurfaceFields(relief, located.vertexCellIndices, located.barycentricWeights, located);
            hintTriangleIndex = singleTriangleRegion->triangleIndex;
            return located;
        }
    }

    const auto location =
        world::voronoiSphere::locateDelaunayBarycentricWithHint(*relief.grid, located.direction, hintTriangleIndex);
    located.nearestCellIndex = location.nearestCellIndex;
    located.triangleIndex = location.triangleIndex;
    located.vertexCellIndices = location.vertexCellIndices;
    located.barycentricWeights = location.barycentricWeights;
    const auto firstVertexIndex = location.vertexCellIndices[0U];
    const auto secondVertexIndex = location.vertexCellIndices[1U];
    const auto thirdVertexIndex = location.vertexCellIndices[2U];
    const double firstWeight = location.barycentricWeights[0U];
    const double secondWeight = location.barycentricWeights[1U];
    const double thirdWeight = location.barycentricWeights[2U];

    located.vertexElevations = {
        relief.cellElevationsMeters[firstVertexIndex],
        relief.cellElevationsMeters[secondVertexIndex],
        relief.cellElevationsMeters[thirdVertexIndex],
    };
    if (!elevationOnly) {
        if (relief.hasPlasticDamage) {
            located.vertexDamages = {
                static_cast<double>(relief.cellPlasticDamages[firstVertexIndex]),
                static_cast<double>(relief.cellPlasticDamages[secondVertexIndex]),
                static_cast<double>(relief.cellPlasticDamages[thirdVertexIndex]),
            };
        }
        located.vertexHorizons = relief.hasStratigraphy
                                     ? std::array<double, 3U>{relief.cellHorizonElevationsMeters[firstVertexIndex],
                                                              relief.cellHorizonElevationsMeters[secondVertexIndex],
                                                              relief.cellHorizonElevationsMeters[thirdVertexIndex]}
                                     : located.vertexElevations;
        if (relief.cellSlopeMagnitudes.size() == relief.cellElevationsMeters.size()) {
            located.vertexSlopes = {
                static_cast<double>(relief.cellSlopeMagnitudes[firstVertexIndex]),
                static_cast<double>(relief.cellSlopeMagnitudes[secondVertexIndex]),
                static_cast<double>(relief.cellSlopeMagnitudes[thirdVertexIndex]),
            };
        }
        if (relief.hasStratigraphy) {
            located.vertexStratigraphy = {
                relief.cellStratigraphy[firstVertexIndex],
                relief.cellStratigraphy[secondVertexIndex],
                relief.cellStratigraphy[thirdVertexIndex],
            };
        }
        if (!relief.cellMatteAlbedoRgb.empty()) {
            located.fallbackAlbedo = static_cast<float>(firstWeight) * relief.cellMatteAlbedoRgb[firstVertexIndex] +
                                     static_cast<float>(secondWeight) * relief.cellMatteAlbedoRgb[secondVertexIndex] +
                                     static_cast<float>(thirdWeight) * relief.cellMatteAlbedoRgb[thirdVertexIndex];
        }
        if (relief.processFields.valid && relief.processFields.columnCount() == relief.grid->totalCellCount) {
            located.processSample = interpolateSurfaceProcessPoint(
                relief.processFields, relief.cellPlasticDamages, located.vertexCellIndices, located.barycentricWeights);
            located.hasProcessSample = true;
        }
    }
    if (!relief.cellSurfaceTemperaturesKelvin.empty()) {
        located.surfaceTemperatureKelvin = static_cast<float>(
            firstWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[firstVertexIndex]) +
            secondWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[secondVertexIndex]) +
            thirdWeight * static_cast<double>(relief.cellSurfaceTemperaturesKelvin[thirdVertexIndex]));
    }
    populateLocatedMoltenSurfaceFields(relief, located.vertexCellIndices, located.barycentricWeights, located);
    return located;
}

} // namespace derivean::engine::surfaceExplorer
