#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "archetype-instances/fn/VolumetricSurfaceSupportBinGrid.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <span>

namespace derivean::render::archetypeInstances::detail {

[[nodiscard]] inline ChartSurfaceSupportSample sampleCdlodHeightfieldSupport(
    double chartEastMeters, double chartSouthMeters, double originEastMeters, double originSouthMeters,
    std::uint32_t tileCellsPerSide, double vertexSpacingMeters, std::span<const double> haloFineElevations,
    std::uint32_t haloGridSide) noexcept {
    const double gridEast = (chartEastMeters - originEastMeters) / vertexSpacingMeters;
    const double gridSouth = (chartSouthMeters - originSouthMeters) / vertexSpacingMeters;
    if (!(gridEast >= 0.0 && gridEast <= static_cast<double>(tileCellsPerSide) && gridSouth >= 0.0 &&
          gridSouth <= static_cast<double>(tileCellsPerSide))) {
        return {};
    }
    const std::uint32_t cellEast =
        std::min(tileCellsPerSide - 1U, static_cast<std::uint32_t>(std::max(0.0, std::floor(gridEast))));
    const std::uint32_t cellSouth =
        std::min(tileCellsPerSide - 1U, static_cast<std::uint32_t>(std::max(0.0, std::floor(gridSouth))));
    const double fractionEast = std::clamp(gridEast - static_cast<double>(cellEast), 0.0, 1.0);
    const double fractionSouth = std::clamp(gridSouth - static_cast<double>(cellSouth), 0.0, 1.0);
    const std::size_t baseSlot = static_cast<std::size_t>(cellSouth + 1U) * haloGridSide + (cellEast + 1U);
    if (baseSlot + haloGridSide + 1U >= haloFineElevations.size()) {
        return {};
    }
    const double elevationNorthWest = haloFineElevations[baseSlot];
    const double elevationNorthEast = haloFineElevations[baseSlot + 1U];
    const double elevationSouthWest = haloFineElevations[baseSlot + haloGridSide];
    const double elevationSouthEast = haloFineElevations[baseSlot + haloGridSide + 1U];
    const double elevationMeters =
        std::lerp(std::lerp(elevationNorthWest, elevationNorthEast, fractionEast),
                  std::lerp(elevationSouthWest, elevationSouthEast, fractionEast), fractionSouth);
    const double gradientEast = ((elevationNorthEast - elevationNorthWest) * (1.0 - fractionSouth) +
                                 (elevationSouthEast - elevationSouthWest) * fractionSouth) /
                                vertexSpacingMeters;
    const double gradientSouth = ((elevationSouthWest - elevationNorthWest) * (1.0 - fractionEast) +
                                  (elevationSouthEast - elevationNorthEast) * fractionEast) /
                                 vertexSpacingMeters;
    const glm::vec3 chartNormal =
        glm::normalize(glm::vec3{static_cast<float>(-gradientEast), 1.0f, static_cast<float>(-gradientSouth)});
    if (chartNormal.y < archetypeInstanceMinimumSupportNormalUp) {
        return {};
    }
    return ChartSurfaceSupportSample{.elevationMeters = elevationMeters, .chartNormalUnit = chartNormal, .valid = true};
}

[[nodiscard]] inline ChartSurfaceSupportSample sampleVolumetricSurfaceSupport(
    double chartEastMeters, double chartSouthMeters, std::span<const world::VolumetricTerrainGpuVertex> vertices,
    std::span<const std::uint16_t> paddedIndices, std::span<const VolumetricSupportSubDrawRange> subDraws) noexcept {
    thread_local VolumetricSurfaceSupportBinGrid cachedGrid{};
    if (cachedGrid.cachedVertexPointer != vertices.data() || cachedGrid.cachedVertexCount != vertices.size() ||
        cachedGrid.cachedIndexPointer != paddedIndices.data() || cachedGrid.cachedIndexCount != paddedIndices.size() ||
        cachedGrid.cachedSubDrawCount != subDraws.size()) {
        cachedGrid.build(vertices, paddedIndices, subDraws);
    }
    return cachedGrid.sample(chartEastMeters, chartSouthMeters);
}

} // namespace derivean::render::archetypeInstances::detail
