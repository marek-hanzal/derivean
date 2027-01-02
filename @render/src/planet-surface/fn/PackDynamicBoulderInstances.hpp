#pragma once

#include "planet-surface/schema/DynamicBoulderArchetypeRange.hpp"
#include "surface-bolides/schema/DynamicSurfaceVoxelInstance.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <glm/mat3x3.hpp>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world {

inline constexpr std::uint32_t wordsPerDynamicBoulderInstance = 4U;

[[nodiscard]] inline glm::quat normalizeBoulderOrientation(const glm::quat& orientation,
                                                           const glm::quat& fallbackOrientation) noexcept {
    const float quaternionLength = glm::length(orientation);
    if (!(quaternionLength > 1.0e-6f) || !std::isfinite(quaternionLength)) {
        return fallbackOrientation;
    }
    return orientation / quaternionLength;
}

// Single-pass instance packer for GPU-driven single-indirect-draw rock boulders: embeds each instance's archetype
// (firstIndex, indexCount) directly into word3.yz so one SDL_DrawGPUPrimitivesIndirect call renders all archetypes.
inline void packDynamicBoulderInstances(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    double radiusMeters, const std::array<DynamicBoulderArchetypeRange, dynamicBoulderArchetypeCount>& archetypeRanges,
    std::span<const engine::surfaceBolides::DynamicSurfaceVoxelInstance> instances,
    glm::vec4* destinationWords) noexcept {
    const glm::dvec3 observerWorldMeters =
        engine::surfaceExplorer::surfaceDirectionToWorld(explorer, view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
    const glm::mat3 worldToChartMatrix =
        glm::transpose(glm::mat3(glm::vec3(explorer.east), glm::vec3(explorer.up), glm::vec3(explorer.south)));
    const glm::quat worldToChartQuaternion = glm::normalize(glm::quat_cast(worldToChartMatrix));

    std::uint32_t destinationIndex = 0U;
    for (const auto& instance : instances) {
        const std::uint32_t archetypeIndex = instance.materialSeed & (dynamicBoulderArchetypeCount - 1U);
        const DynamicBoulderArchetypeRange& range = archetypeRanges[archetypeIndex];
        glm::vec4* writeCursor = destinationWords + destinationIndex * wordsPerDynamicBoulderInstance;
        ++destinationIndex;

        const glm::dvec3 deltaWorldMeters = instance.worldPositionMeters - observerWorldMeters;
        const glm::vec3 eyeRelativeChartMeters{
            static_cast<float>(glm::dot(deltaWorldMeters, explorer.east)),
            static_cast<float>(glm::dot(deltaWorldMeters, explorer.up)),
            static_cast<float>(glm::dot(deltaWorldMeters, explorer.south)),
        };
        const glm::quat chartOrientation =
            normalizeBoulderOrientation(worldToChartQuaternion * instance.worldOrientation, worldToChartQuaternion);
        const float boulderDiameterMeters = std::max(instance.voxelEdgeMeters, 0.04f);

        writeCursor[0] = glm::vec4(eyeRelativeChartMeters, boulderDiameterMeters);
        writeCursor[1] = glm::vec4(chartOrientation.x, chartOrientation.y, chartOrientation.z, chartOrientation.w);
        writeCursor[2] = glm::vec4(instance.matteAlbedoRgb, instance.temperatureKelvin);
        const std::uint32_t safeSeedBits = 0x20000000U | (instance.materialSeed & 0x1FFFFFFFU);
        writeCursor[3] = glm::vec4(std::bit_cast<float>(safeSeedBits), std::bit_cast<float>(range.firstIndex),
                                   std::bit_cast<float>(range.indexCount), 0.0f);
    }
}

} // namespace derivean::render::world
