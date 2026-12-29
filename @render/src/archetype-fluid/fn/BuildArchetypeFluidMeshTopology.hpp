#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::archetypeFluid::detail {

struct SampledFluidNode {
    double eastMeters = 0.0;
    double southMeters = 0.0;
    double terrainElevationMeters = 0.0;
    double fluidSurfaceElevationMeters = 0.0;
    double fluidDepthMeters = 0.0;
    float fluidTemperatureKelvin = 288.15f;
    float fluidMeltFraction = 0.0f;
    float coolingCrustSkinFraction = 0.0f;
    float surfaceIceCoverFraction = 0.0f;
    float flowVelocityMetersPerSecond = 0.0f;
    glm::vec3 opticalAbsorptionRgb{0.0f, 0.0f, 0.0f};
    bool hasFluid = false;
};

[[nodiscard]] constexpr std::size_t fluidGridSlotIndex(std::uint32_t eastIndex, std::uint32_t southIndex) noexcept {
    return static_cast<std::size_t>(southIndex) * static_cast<std::size_t>(archetypeFluidGridPointsPerSide) +
           static_cast<std::size_t>(eastIndex);
}

inline void resolveDryShorelineBorderNodes(
    std::array<SampledFluidNode, archetypeFluidVertexCountPerTile>& nodes) noexcept {
    constexpr std::uint32_t gridSide = archetypeFluidGridPointsPerSide;
    std::array<SampledFluidNode, archetypeFluidVertexCountPerTile> resolvedNodes = nodes;

    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const std::size_t slot = fluidGridSlotIndex(eastIndex, southIndex);
            if (nodes[slot].hasFluid) {
                continue;
            }
            double elevationSum = 0.0;
            float temperatureSum = 0.0f;
            float meltSum = 0.0f;
            float crustSkinSum = 0.0f;
            float iceSum = 0.0f;
            float velocitySum = 0.0f;
            glm::vec3 absorptionSum{0.0f, 0.0f, 0.0f};
            int wetNeighborCount = 0;

            for (int deltaSouth = -1; deltaSouth <= 1; ++deltaSouth) {
                const int neighborSouth = static_cast<int>(southIndex) + deltaSouth;
                if (neighborSouth < 0 || neighborSouth >= static_cast<int>(gridSide)) {
                    continue;
                }
                for (int deltaEast = -1; deltaEast <= 1; ++deltaEast) {
                    const int neighborEast = static_cast<int>(eastIndex) + deltaEast;
                    if ((deltaEast == 0 && deltaSouth == 0) || neighborEast < 0 ||
                        neighborEast >= static_cast<int>(gridSide)) {
                        continue;
                    }
                    const SampledFluidNode& neighbor =
                        nodes[fluidGridSlotIndex(static_cast<std::uint32_t>(neighborEast),
                                                 static_cast<std::uint32_t>(neighborSouth))];
                    if (!neighbor.hasFluid) {
                        continue;
                    }
                    elevationSum += neighbor.fluidSurfaceElevationMeters;
                    temperatureSum += neighbor.fluidTemperatureKelvin;
                    meltSum += neighbor.fluidMeltFraction;
                    crustSkinSum += neighbor.coolingCrustSkinFraction;
                    iceSum += neighbor.surfaceIceCoverFraction;
                    velocitySum += neighbor.flowVelocityMetersPerSecond;
                    absorptionSum += neighbor.opticalAbsorptionRgb;
                    ++wetNeighborCount;
                }
            }

            if (wetNeighborCount > 0) {
                const double inverseCount = 1.0 / static_cast<double>(wetNeighborCount);
                const float inverseCountFloat = static_cast<float>(inverseCount);
                SampledFluidNode& target = resolvedNodes[slot];
                const double neighborFluidElevation = elevationSum * inverseCount;
                target.fluidSurfaceElevationMeters = std::min(neighborFluidElevation, target.terrainElevationMeters);
                target.fluidDepthMeters = 0.0;
                target.fluidTemperatureKelvin = temperatureSum * inverseCountFloat;
                target.fluidMeltFraction = meltSum * inverseCountFloat;
                target.coolingCrustSkinFraction = crustSkinSum * inverseCountFloat;
                target.surfaceIceCoverFraction = iceSum * inverseCountFloat;
                target.flowVelocityMetersPerSecond = velocitySum * inverseCountFloat;
                target.opticalAbsorptionRgb = absorptionSum * inverseCountFloat;
            }
        }
    }
    nodes = resolvedNodes;
}

[[nodiscard]] inline glm::vec3 computeFluidChartNormal(
    const std::array<SampledFluidNode, archetypeFluidVertexCountPerTile>& nodes, std::uint32_t eastIndex,
    std::uint32_t southIndex, double nodeSpacingMeters) noexcept {
    constexpr std::uint32_t lastIndex = archetypeFluidGridPointsPerSide - 1U;
    const std::uint32_t westNeighbor = eastIndex > 0U ? eastIndex - 1U : eastIndex;
    const std::uint32_t eastNeighbor = eastIndex < lastIndex ? eastIndex + 1U : eastIndex;
    const std::uint32_t northNeighbor = southIndex > 0U ? southIndex - 1U : southIndex;
    const std::uint32_t southNeighbor = southIndex < lastIndex ? southIndex + 1U : southIndex;

    const double spanEastMeters = std::max(1.0e-4, static_cast<double>(eastNeighbor - westNeighbor) * nodeSpacingMeters);
    const double spanSouthMeters =
        std::max(1.0e-4, static_cast<double>(southNeighbor - northNeighbor) * nodeSpacingMeters);
    const double derivativeEast =
        (nodes[fluidGridSlotIndex(eastNeighbor, southIndex)].fluidSurfaceElevationMeters -
         nodes[fluidGridSlotIndex(westNeighbor, southIndex)].fluidSurfaceElevationMeters) /
        spanEastMeters;
    const double derivativeSouth =
        (nodes[fluidGridSlotIndex(eastIndex, southNeighbor)].fluidSurfaceElevationMeters -
         nodes[fluidGridSlotIndex(eastIndex, northNeighbor)].fluidSurfaceElevationMeters) /
        spanSouthMeters;
    const glm::dvec3 normal = glm::normalize(glm::dvec3{-derivativeEast, 1.0, -derivativeSouth});
    return glm::vec3{static_cast<float>(normal.x), static_cast<float>(normal.y), static_cast<float>(normal.z)};
}

// Emits crack-free 2x2 macro-cell fan triangulation honoring coarseEdgesMask (zero T-junctions on 2:1 LOD seams).
inline void emitStitchedFluidIndices(const std::array<SampledFluidNode, archetypeFluidVertexCountPerTile>& nodes,
                                     std::uint8_t coarseEdgesMask, std::vector<std::uint16_t>& indicesOut) {
    indicesOut.clear();
    indicesOut.reserve(archetypeFluidMaximumIndexCountPerTile);

    const auto appendTriangleIfWet = [&](std::uint32_t vertexZero, std::uint32_t vertexOne,
                                         std::uint32_t vertexTwo) {
        if (!nodes[vertexZero].hasFluid && !nodes[vertexOne].hasFluid && !nodes[vertexTwo].hasFluid) {
            return;
        }
        indicesOut.push_back(static_cast<std::uint16_t>(vertexZero));
        indicesOut.push_back(static_cast<std::uint16_t>(vertexOne));
        indicesOut.push_back(static_cast<std::uint16_t>(vertexTwo));
    };

    const bool stitchWest = (coarseEdgesMask & engine::surfaceExplorer::westCoarseEdge) != 0U;
    const bool stitchEast = (coarseEdgesMask & engine::surfaceExplorer::eastCoarseEdge) != 0U;
    const bool stitchNorth = (coarseEdgesMask & engine::surfaceExplorer::northCoarseEdge) != 0U;
    const bool stitchSouth = (coarseEdgesMask & engine::surfaceExplorer::southCoarseEdge) != 0U;

    for (std::uint32_t macroSouth = 0U; macroSouth < archetypeFluidMacroCellsPerSide; ++macroSouth) {
        const std::uint32_t southZero = macroSouth * 2U;
        const std::uint32_t southMiddle = southZero + 1U;
        const std::uint32_t southTwo = southZero + 2U;
        for (std::uint32_t macroEast = 0U; macroEast < archetypeFluidMacroCellsPerSide; ++macroEast) {
            const std::uint32_t eastZero = macroEast * 2U;
            const std::uint32_t eastMiddle = eastZero + 1U;
            const std::uint32_t eastTwo = eastZero + 2U;

            const auto center = static_cast<std::uint32_t>(fluidGridSlotIndex(eastMiddle, southMiddle));
            const auto northWest = static_cast<std::uint32_t>(fluidGridSlotIndex(eastZero, southZero));
            const auto northMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastMiddle, southZero));
            const auto northEast = static_cast<std::uint32_t>(fluidGridSlotIndex(eastTwo, southZero));
            const auto eastBorderMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastTwo, southMiddle));
            const auto southEast = static_cast<std::uint32_t>(fluidGridSlotIndex(eastTwo, southTwo));
            const auto southBorderMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastMiddle, southTwo));
            const auto southWest = static_cast<std::uint32_t>(fluidGridSlotIndex(eastZero, southTwo));
            const auto westBorderMiddle = static_cast<std::uint32_t>(fluidGridSlotIndex(eastZero, southMiddle));

            if (macroSouth == 0U && stitchNorth) {
                appendTriangleIfWet(northWest, center, northEast);
            } else {
                appendTriangleIfWet(northWest, center, northMiddle);
                appendTriangleIfWet(northMiddle, center, northEast);
            }
            if (macroEast + 1U == archetypeFluidMacroCellsPerSide && stitchEast) {
                appendTriangleIfWet(northEast, center, southEast);
            } else {
                appendTriangleIfWet(northEast, center, eastBorderMiddle);
                appendTriangleIfWet(eastBorderMiddle, center, southEast);
            }
            if (macroSouth + 1U == archetypeFluidMacroCellsPerSide && stitchSouth) {
                appendTriangleIfWet(southEast, center, southWest);
            } else {
                appendTriangleIfWet(southEast, center, southBorderMiddle);
                appendTriangleIfWet(southBorderMiddle, center, southWest);
            }
            if (macroEast == 0U && stitchWest) {
                appendTriangleIfWet(southWest, center, northWest);
            } else {
                appendTriangleIfWet(southWest, center, westBorderMiddle);
                appendTriangleIfWet(westBorderMiddle, center, northWest);
            }
        }
    }
}

} // namespace derivean::render::archetypeFluid::detail
