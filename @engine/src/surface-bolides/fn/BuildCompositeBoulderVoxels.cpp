#include "surface-bolides/fn/InternalDynamicBolideVoxels.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceBolides::detail {
namespace {

struct CompositeBoulderChildCell {
    std::int8_t minimumCellX = 0;
    std::int8_t minimumCellY = 0;
    std::int8_t minimumCellZ = 0;
    std::uint8_t edgeCellCount = 1U;
};

struct CompositeBoulderTemplate {
    std::uint8_t childCount = 0U;
    std::array<CompositeBoulderChildCell, 6U> children{};
};

// Non-overlapping face-adjacent fractured rock templates on the 0.25 m lattice (zero heap allocation).
constexpr std::array<CompositeBoulderTemplate, 6U> mediumCompositeBoulderTemplates{{
    {3U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 1, 0, 1U}}}},
    {4U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 1, 0, 1U}, {0, 0, 1, 1U}}}},
    {4U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 0, 1, 1U}, {1, 1, 0, 1U}}}},
    {5U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 0, 1, 1U}, {1, 0, 1, 1U}, {0, 1, 0, 1U}}}},
    {5U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}, {0, 1, 0, 1U}, {1, 1, 0, 1U}, {0, 0, 1, 1U}}}},
    {2U, {{{0, 0, 0, 1U}, {1, 0, 0, 1U}}}},
}};

constexpr std::array<CompositeBoulderTemplate, 4U> largeCompositeBoulderTemplates{{
    {5U, {{{0, 0, 0, 2U}, {2, 0, 0, 1U}, {2, 0, 1, 1U}, {0, 2, 0, 1U}, {1, 1, 2, 1U}}}},
    {4U, {{{0, 0, 0, 2U}, {2, 0, 1, 1U}, {1, 2, 0, 1U}, {0, 0, 2, 1U}}}},
    {6U, {{{0, 0, 0, 2U}, {2, 0, 0, 1U}, {2, 1, 0, 1U}, {0, 0, 2, 1U}, {1, 0, 2, 1U}, {0, 2, 1, 1U}}}},
    {5U, {{{0, 0, 0, 2U}, {2, 1, 0, 1U}, {1, 2, 1, 1U}, {0, 1, 2, 1U}, {2, 0, 1, 1U}}}},
}};

constexpr std::array<CompositeBoulderTemplate, 4U> monolithicCompositeBoulderTemplates{{
    {5U, {{{0, 0, 0, 2U}, {2, 0, 0, 2U}, {0, 2, 0, 2U}, {2, 2, 0, 1U}, {1, 0, 2, 1U}}}},
    {6U, {{{0, 0, 0, 2U}, {2, 0, 0, 2U}, {0, 0, 2, 2U}, {0, 2, 0, 1U}, {1, 2, 0, 1U}, {2, 0, 2, 1U}}}},
    {5U, {{{0, 0, 0, 2U}, {1, 2, 0, 2U}, {2, 0, 0, 1U}, {2, 0, 1, 1U}, {0, 1, 2, 1U}}}},
    {6U, {{{0, 0, 0, 2U}, {2, 0, 0, 2U}, {0, 2, 1, 2U}, {0, 0, 2, 1U}, {2, 2, 0, 1U}, {1, 0, 2, 1U}}}},
}};

[[nodiscard]] glm::vec3 applyGridAlignedOctahedralSymmetry(const glm::vec3& localOffset,
                                                           std::uint64_t symmetryBits) noexcept {
    constexpr std::array<std::array<int, 3U>, 6U> axisPermutations{{
        {0, 1, 2},
        {0, 2, 1},
        {1, 0, 2},
        {1, 2, 0},
        {2, 0, 1},
        {2, 1, 0},
    }};
    const auto& permutation = axisPermutations[static_cast<std::size_t>(symmetryBits % 6U)];
    const std::uint64_t signBits = symmetryBits / 6U;
    const float signX = (signBits & 1U) != 0U ? -1.0f : 1.0f;
    const float signY = (signBits & 2U) != 0U ? -1.0f : 1.0f;
    const float signZ = (signBits & 4U) != 0U ? -1.0f : 1.0f;
    return {
        localOffset[permutation[0U]] * signX,
        localOffset[permutation[1U]] * signY,
        localOffset[permutation[2U]] * signZ,
    };
}

} // namespace

void appendCompositeBoulderVoxelInstances(const ActiveBallisticEjectaVoxel& ejecta,
                                          std::vector<DynamicSurfaceVoxelInstance>& instancesOut) {
    using namespace simulation::crustalImpacts;
    const std::uint64_t baseSeedHash =
        advanceDeterministicImpactHash(static_cast<std::uint64_t>(ejecta.materialSeed) ^ 0xC0517EB001DEULL);
    const CompositeBoulderTemplate* selectedTemplate = nullptr;
    if (ejecta.voxelEdgeMeters >= 0.90f) {
        selectedTemplate = &monolithicCompositeBoulderTemplates[static_cast<std::size_t>(
            baseSeedHash % monolithicCompositeBoulderTemplates.size())];
    } else if (ejecta.voxelEdgeMeters >= 0.70f) {
        selectedTemplate = &largeCompositeBoulderTemplates[static_cast<std::size_t>(
            baseSeedHash % largeCompositeBoulderTemplates.size())];
    } else {
        selectedTemplate = &mediumCompositeBoulderTemplates[static_cast<std::size_t>(
            baseSeedHash % mediumCompositeBoulderTemplates.size())];
    }

    const std::size_t childCount = static_cast<std::size_t>(selectedTemplate->childCount);
    glm::vec3 weightedCentroidCells{0.0f, 0.0f, 0.0f};
    float totalWeight = 0.0f;
    for (std::size_t childIndex = 0U; childIndex < childCount; ++childIndex) {
        const auto& child = selectedTemplate->children[childIndex];
        const float edgeCells = static_cast<float>(child.edgeCellCount);
        const float childVolumeWeight = edgeCells * edgeCells * edgeCells;
        const glm::vec3 childCenterCells{
            static_cast<float>(child.minimumCellX) + 0.5f * edgeCells,
            static_cast<float>(child.minimumCellY) + 0.5f * edgeCells,
            static_cast<float>(child.minimumCellZ) + 0.5f * edgeCells,
        };
        weightedCentroidCells += childCenterCells * childVolumeWeight;
        totalWeight += childVolumeWeight;
    }
    const glm::vec3 centroidCells = totalWeight > 0.0f ? (weightedCentroidCells / totalWeight) : glm::vec3{0.0f};
    const std::uint64_t symmetryBits = advanceDeterministicImpactHash(baseSeedHash ^ 0x9E3779B97F4A7C15ULL);
    const bool hasSecondaryMaterial =
        glm::dot(ejecta.secondaryMatteAlbedoRgb, ejecta.secondaryMatteAlbedoRgb) > 1.0e-6f;
    const float childGridUnitMeters = static_cast<float>(localBolideVoxelMinimumEdgeMeters);

    for (std::size_t childIndex = 0U; childIndex < childCount; ++childIndex) {
        const auto& child = selectedTemplate->children[childIndex];
        const float edgeCells = static_cast<float>(child.edgeCellCount);
        const glm::vec3 centeredCells{
            static_cast<float>(child.minimumCellX) + 0.5f * edgeCells - centroidCells.x,
            static_cast<float>(child.minimumCellY) + 0.5f * edgeCells - centroidCells.y,
            static_cast<float>(child.minimumCellZ) + 0.5f * edgeCells - centroidCells.z,
        };
        const glm::vec3 orientedLocalOffsetMeters =
            applyGridAlignedOctahedralSymmetry(centeredCells, symmetryBits) * childGridUnitMeters;
        const glm::dvec3 worldOffsetMeters = glm::dvec3(ejecta.voxelGridOrientation * orientedLocalOffsetMeters);

        const std::uint64_t childHash =
            advanceDeterministicImpactHash(static_cast<std::uint64_t>(ejecta.materialSeed) ^
                                           (static_cast<std::uint64_t>(childIndex + 1U) * 0x9E3779B97F4A7C15ULL));
        const double materialRoll = hashToUnitOpenClosedDouble(childHash);
        const std::uint64_t tintHash = advanceDeterministicImpactHash(childHash);
        const double tintRoll = hashToUnitOpenClosedDouble(tintHash);

        glm::vec3 childAlbedoRgb = ejecta.matteAlbedoRgb;
        float childTemperatureKelvin = ejecta.temperatureKelvin;
        if (childIndex == 0U) {
            const float coreGrainScale = static_cast<float>(0.96 + 0.08 * tintRoll);
            childAlbedoRgb = glm::clamp(ejecta.matteAlbedoRgb * coreGrainScale, glm::vec3{0.028f}, glm::vec3{0.48f});
        } else if (hasSecondaryMaterial && (childIndex + 1U == childCount || materialRoll < 0.42)) {
            const float secondaryGrainScale = static_cast<float>(0.92 + 0.16 * tintRoll);
            childAlbedoRgb =
                glm::clamp(ejecta.secondaryMatteAlbedoRgb * secondaryGrainScale, glm::vec3{0.028f}, glm::vec3{0.48f});
            if (ejecta.secondaryTemperatureKelvin > 0.0f) {
                childTemperatureKelvin = ejecta.secondaryTemperatureKelvin;
            }
        } else {
            const float fractureFaceScale = static_cast<float>(0.80 + 0.34 * tintRoll);
            childAlbedoRgb = glm::clamp(ejecta.matteAlbedoRgb * fractureFaceScale, glm::vec3{0.028f}, glm::vec3{0.48f});
            const float edgeThermalFactor = static_cast<float>(0.92 + 0.16 * materialRoll);
            const float minimumEdgeTemperatureKelvin = std::max(ejecta.ambientTemperatureKelvin, 0.0f);
            const float maximumEdgeTemperatureKelvin =
                std::max({minimumEdgeTemperatureKelvin, ejecta.temperatureKelvin, 2'350.0f});
            childTemperatureKelvin = std::clamp(ejecta.temperatureKelvin * edgeThermalFactor,
                                                minimumEdgeTemperatureKelvin, maximumEdgeTemperatureKelvin);
        }

        instancesOut.push_back(DynamicSurfaceVoxelInstance{
            .worldPositionMeters = ejecta.worldPositionMeters + worldOffsetMeters,
            .worldOrientation = ejecta.voxelGridOrientation,
            .voxelEdgeMeters = edgeCells * childGridUnitMeters,
            .matteAlbedoRgb = childAlbedoRgb,
            .temperatureKelvin = childTemperatureKelvin,
            .materialSeed = static_cast<std::uint32_t>(childHash & 0xFFFFFFFFULL),
        });
    }
}

} // namespace derivean::engine::surfaceBolides::detail
