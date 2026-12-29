#pragma once

#include "archetype-fluid/constant/ArchetypeFluidRenderConstants.hpp"
#include "archetype-fluid/fn/BuildArchetypeFluidStitchedIndices.hpp"
#include "archetype-fluid/schema/ArchetypeFluidGpuVertex.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::archetypeFluid::detail {

struct SampledFluidNode {
    double eastMeters = 0.0;
    double southMeters = 0.0;
    double terrainElevationMeters = 0.0;
    double fluidSurfaceElevationMeters = 0.0;
    double waterSurfaceReferenceElevationMeters = 0.0;
    double fluidDepthMeters = 0.0;
    float fluidTemperatureKelvin = 288.15f;
    float fluidMeltFraction = 0.0f;
    float coolingCrustSkinFraction = 0.0f;
    float surfaceIceCoverFraction = 0.0f;
    float flowVelocityMetersPerSecond = 0.0f;
    float oceanSignificantWaveHeightMeters = 0.0f;
    float oceanPeakWavePeriodSeconds = 0.0f;
    float dominantWaveDirectionChartEast = 1.0f;
    float dominantWaveDirectionChartSouth = 0.0f;
    glm::vec3 opticalAbsorptionRgb{0.0f, 0.0f, 0.0f};
    bool hasFluid = false;
    bool hasNearbyWaterSurface = false;
};

inline void resolveDryShorelineBorderNodes(
    std::array<SampledFluidNode, archetypeFluidSurfaceVertexCountPerTile>& nodes) noexcept {
    constexpr std::uint32_t gridSide = archetypeFluidGridPointsPerSide;
    thread_local std::array<SampledFluidNode, archetypeFluidSurfaceVertexCountPerTile> resolvedNodes{};
    resolvedNodes = nodes;

    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const std::size_t slot = fluidGridSlotIndex(eastIndex, southIndex);
            if (nodes[slot].hasFluid) {
                continue;
            }
            SampledFluidNode& target = resolvedNodes[slot];
            const float existingAbsorptionSum =
                target.opticalAbsorptionRgb.r + target.opticalAbsorptionRgb.g + target.opticalAbsorptionRgb.b;
            if (target.hasNearbyWaterSurface) {
                // Use the exact deterministic local water reference elevation so shared dry shoreline vertices across
                // adjacent independent tiles agree bit-for-bit without inspecting neighboring tiles.
                target.fluidSurfaceElevationMeters =
                    std::min(target.waterSurfaceReferenceElevationMeters, target.terrainElevationMeters);
                target.fluidDepthMeters = 0.0;
                target.oceanSignificantWaveHeightMeters = 0.0f;
                if (existingAbsorptionSum > 1.0e-5f) {
                    continue;
                }
            }
            double elevationSum = 0.0;
            float temperatureSum = 0.0f;
            float meltSum = 0.0f;
            float crustSkinSum = 0.0f;
            float iceSum = 0.0f;
            float velocitySum = 0.0f;
            float directionEastSum = 0.0f;
            float directionSouthSum = 0.0f;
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
                    const SampledFluidNode& neighbor = nodes[fluidGridSlotIndex(
                        static_cast<std::uint32_t>(neighborEast), static_cast<std::uint32_t>(neighborSouth))];
                    if (!neighbor.hasFluid) {
                        continue;
                    }
                    elevationSum += neighbor.fluidSurfaceElevationMeters;
                    temperatureSum += neighbor.fluidTemperatureKelvin;
                    meltSum += neighbor.fluidMeltFraction;
                    crustSkinSum += neighbor.coolingCrustSkinFraction;
                    iceSum += neighbor.surfaceIceCoverFraction;
                    velocitySum += neighbor.flowVelocityMetersPerSecond;
                    directionEastSum += neighbor.dominantWaveDirectionChartEast;
                    directionSouthSum += neighbor.dominantWaveDirectionChartSouth;
                    absorptionSum += neighbor.opticalAbsorptionRgb;
                    ++wetNeighborCount;
                }
            }

            if (wetNeighborCount > 0) {
                const double inverseCount = 1.0 / static_cast<double>(wetNeighborCount);
                const float inverseCountFloat = static_cast<float>(inverseCount);
                if (!target.hasNearbyWaterSurface) {
                    target.fluidSurfaceElevationMeters =
                        std::min(elevationSum * inverseCount, target.terrainElevationMeters);
                }
                target.fluidDepthMeters = 0.0;
                target.fluidTemperatureKelvin = temperatureSum * inverseCountFloat;
                target.fluidMeltFraction = meltSum * inverseCountFloat;
                target.coolingCrustSkinFraction = crustSkinSum * inverseCountFloat;
                target.surfaceIceCoverFraction = iceSum * inverseCountFloat;
                target.flowVelocityMetersPerSecond = velocitySum * inverseCountFloat;
                target.opticalAbsorptionRgb = absorptionSum * inverseCountFloat;
                target.oceanSignificantWaveHeightMeters = 0.0f;
                const float directionLength = std::hypot(directionEastSum, directionSouthSum);
                if (directionLength > 1.0e-5f) {
                    target.dominantWaveDirectionChartEast = directionEastSum / directionLength;
                    target.dominantWaveDirectionChartSouth = directionSouthSum / directionLength;
                }
            }
        }
    }
    nodes = resolvedNodes;
}

[[nodiscard]] inline glm::vec3 computeFluidChartNormal(
    const std::array<SampledFluidNode, archetypeFluidSurfaceVertexCountPerTile>& nodes, std::uint32_t eastIndex,
    std::uint32_t southIndex, double nodeSpacingMeters) noexcept {
    constexpr std::uint32_t lastIndex = archetypeFluidGridPointsPerSide - 1U;
    const std::uint32_t westNeighbor = eastIndex > 0U ? eastIndex - 1U : eastIndex;
    const std::uint32_t eastNeighbor = eastIndex < lastIndex ? eastIndex + 1U : eastIndex;
    const std::uint32_t northNeighbor = southIndex > 0U ? southIndex - 1U : southIndex;
    const std::uint32_t southNeighbor = southIndex < lastIndex ? southIndex + 1U : southIndex;

    const double spanEastMeters =
        std::max(1.0e-4, static_cast<double>(eastNeighbor - westNeighbor) * nodeSpacingMeters);
    const double spanSouthMeters =
        std::max(1.0e-4, static_cast<double>(southNeighbor - northNeighbor) * nodeSpacingMeters);
    const double derivativeEast = (nodes[fluidGridSlotIndex(eastNeighbor, southIndex)].fluidSurfaceElevationMeters -
                                   nodes[fluidGridSlotIndex(westNeighbor, southIndex)].fluidSurfaceElevationMeters) /
                                  spanEastMeters;
    const double derivativeSouth = (nodes[fluidGridSlotIndex(eastIndex, southNeighbor)].fluidSurfaceElevationMeters -
                                    nodes[fluidGridSlotIndex(eastIndex, northNeighbor)].fluidSurfaceElevationMeters) /
                                   spanSouthMeters;
    const glm::dvec3 normal = glm::normalize(glm::dvec3{-derivativeEast, 1.0, -derivativeSouth});
    return glm::vec3{static_cast<float>(normal.x), static_cast<float>(normal.y), static_cast<float>(normal.z)};
}

[[nodiscard]] inline ArchetypeFluidGpuVertex packArchetypeFluidGpuVertex(const SampledFluidNode& node,
                                                                         const glm::vec3& chartNormal) noexcept {
    return ArchetypeFluidGpuVertex{
        .chartPositionAndDepthMeters = {static_cast<float>(node.eastMeters),
                                        static_cast<float>(node.fluidSurfaceElevationMeters),
                                        static_cast<float>(node.southMeters),
                                        static_cast<float>(node.fluidDepthMeters)},
        .chartNormalAndTemperatureKelvin = {chartNormal.x, chartNormal.y, chartNormal.z, node.fluidTemperatureKelvin},
        .meltIcePresenceAndVelocity = {node.fluidMeltFraction, node.surfaceIceCoverFraction,
                                       node.hasFluid ? 1.0f : 0.0f, node.flowVelocityMetersPerSecond},
        .opticalAbsorptionAndCrustSkin = {node.opticalAbsorptionRgb.r, node.opticalAbsorptionRgb.g,
                                          node.opticalAbsorptionRgb.b, node.coolingCrustSkinFraction},
        .oceanWaveStateAndDirectionChart = {node.oceanSignificantWaveHeightMeters, node.oceanPeakWavePeriodSeconds,
                                            node.dominantWaveDirectionChartEast, node.dominantWaveDirectionChartSouth},
    };
}

} // namespace derivean::render::archetypeFluid::detail
