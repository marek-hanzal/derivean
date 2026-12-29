#pragma once

#include "archetype-instances/constant/ArchetypeInstanceConstants.hpp"
#include "archetype-instances/fn/CompileTileArchetypeInstances.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <span>

namespace derivean::render::archetypeInstances::detail {

struct ChartSurfaceSupportSample {
    double elevationMeters = 0.0;
    glm::vec3 chartNormalUnit{0.0f, 1.0f, 0.0f};
    bool valid = false;
};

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
    const double elevation00 = haloFineElevations[baseSlot];
    const double elevation10 = haloFineElevations[baseSlot + 1U];
    const double elevation01 = haloFineElevations[baseSlot + haloGridSide];
    const double elevation11 = haloFineElevations[baseSlot + haloGridSide + 1U];
    const double elevationMeters = std::lerp(std::lerp(elevation00, elevation10, fractionEast),
                                             std::lerp(elevation01, elevation11, fractionEast), fractionSouth);
    const double gradientEast =
        ((elevation10 - elevation00) * (1.0 - fractionSouth) + (elevation11 - elevation01) * fractionSouth) /
        vertexSpacingMeters;
    const double gradientSouth =
        ((elevation01 - elevation00) * (1.0 - fractionEast) + (elevation11 - elevation10) * fractionEast) /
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
    ChartSurfaceSupportSample bestSample{};
    bestSample.elevationMeters = -std::numeric_limits<double>::infinity();
    const float queryEast = static_cast<float>(chartEastMeters);
    const float querySouth = static_cast<float>(chartSouthMeters);

    for (const VolumetricSupportSubDrawRange& subDraw : subDraws) {
        for (std::uint32_t localIndex = 0U; localIndex + 2U < subDraw.triangleIndexCount; localIndex += 3U) {
            const std::size_t indexBase = static_cast<std::size_t>(subDraw.localFirstIndex) + localIndex;
            if (indexBase + 2U >= paddedIndices.size()) {
                break;
            }
            const std::size_t vertexZero =
                static_cast<std::size_t>(subDraw.localFirstVertex) + paddedIndices[indexBase];
            const std::size_t vertexOne =
                static_cast<std::size_t>(subDraw.localFirstVertex) + paddedIndices[indexBase + 1U];
            const std::size_t vertexTwo =
                static_cast<std::size_t>(subDraw.localFirstVertex) + paddedIndices[indexBase + 2U];
            if (vertexZero >= vertices.size() || vertexOne >= vertices.size() || vertexTwo >= vertices.size()) {
                continue;
            }
            const glm::vec3 pointZero(vertices[vertexZero].positionChartAndPackedMaterial);
            const glm::vec3 pointOne(vertices[vertexOne].positionChartAndPackedMaterial);
            const glm::vec3 pointTwo(vertices[vertexTwo].positionChartAndPackedMaterial);
            if (queryEast < std::min({pointZero.x, pointOne.x, pointTwo.x}) ||
                queryEast > std::max({pointZero.x, pointOne.x, pointTwo.x}) ||
                querySouth < std::min({pointZero.z, pointOne.z, pointTwo.z}) ||
                querySouth > std::max({pointZero.z, pointOne.z, pointTwo.z})) {
                continue;
            }
            const float edgeOneEast = pointOne.x - pointZero.x;
            const float edgeOneSouth = pointOne.z - pointZero.z;
            const float edgeTwoEast = pointTwo.x - pointZero.x;
            const float edgeTwoSouth = pointTwo.z - pointZero.z;
            const float determinant = edgeOneEast * edgeTwoSouth - edgeTwoEast * edgeOneSouth;
            if (std::abs(determinant) <= 1.0e-7f) {
                continue;
            }
            const float inverseDeterminant = 1.0f / determinant;
            const float deltaEast = queryEast - pointZero.x;
            const float deltaSouth = querySouth - pointZero.z;
            const float weightOne = (deltaEast * edgeTwoSouth - edgeTwoEast * deltaSouth) * inverseDeterminant;
            const float weightTwo = (edgeOneEast * deltaSouth - deltaEast * edgeOneSouth) * inverseDeterminant;
            if (weightOne < -1.0e-4f || weightTwo < -1.0e-4f || (weightOne + weightTwo) > 1.0001f) {
                continue;
            }
            const glm::vec3 faceCross = glm::cross(pointOne - pointZero, pointTwo - pointZero);
            const float faceLength = glm::length(faceCross);
            if (!(faceLength > 1.0e-6f)) {
                continue;
            }
            glm::vec3 faceNormal = faceCross / faceLength;
            if (faceNormal.y < 0.0f) {
                faceNormal = -faceNormal;
            }
            if (faceNormal.y < archetypeInstanceMinimumSupportNormalUp) {
                continue;
            }
            const double elevationMeters = static_cast<double>(pointZero.y + weightOne * (pointOne.y - pointZero.y) +
                                                               weightTwo * (pointTwo.y - pointZero.y));
            if (elevationMeters > bestSample.elevationMeters) {
                bestSample.elevationMeters = elevationMeters;
                bestSample.chartNormalUnit = faceNormal;
                bestSample.valid = true;
            }
        }
    }
    return bestSample;
}

} // namespace derivean::render::archetypeInstances::detail
