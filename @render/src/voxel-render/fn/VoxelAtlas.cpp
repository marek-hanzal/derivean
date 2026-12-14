#include "voxel-render/fn/VoxelAtlas.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render {
namespace {
using namespace engine::voxelGrid;
constexpr std::array facesByOrdinal{
    VoxelFace::negativeX, VoxelFace::positiveX, VoxelFace::negativeY,
    VoxelFace::positiveY, VoxelFace::negativeZ, VoxelFace::positiveZ,
};
constexpr std::size_t channelsPerMaterial = TexelsPerVoxelMaterial * ChannelsPerVoxelTexel;

std::array<float, 3> localCorner(VoxelIndex voxel, VoxelIndex origin) {
    // All coordinates are at or above the shared origin. Unsigned subtraction keeps their
    // exact separation even when one global coordinate is negative and the other is positive.
    const auto offsetMeters = [](std::int64_t coordinate, std::int64_t anchor) {
        const auto offset = static_cast<std::uint64_t>(coordinate) - static_cast<std::uint64_t>(anchor);
        return static_cast<float>(offset * VoxelEdgeMeters);
    };
    return {offsetMeters(voxel.coordinateX, origin.coordinateX), offsetMeters(voxel.coordinateY, origin.coordinateY),
            offsetMeters(voxel.coordinateZ, origin.coordinateZ)};
}

} // namespace

bool boxesOverlap(VoxelBox first, VoxelBox second) {
    return first.lower.coordinateX < second.upper.coordinateX && second.lower.coordinateX < first.upper.coordinateX &&
           first.lower.coordinateY < second.upper.coordinateY && second.lower.coordinateY < first.upper.coordinateY &&
           first.lower.coordinateZ < second.upper.coordinateZ && second.lower.coordinateZ < first.upper.coordinateZ;
}

bool validTexture(const VoxelMaterialTexture& texture) {
    const auto unitChannel = [](float channel) {
        return channel >= 0 && channel <= 1;
    };
    const auto finiteRadiance = [](float channel) {
        return std::abs(channel) <= std::numeric_limits<float>::max() / 2;
    };
    return std::ranges::all_of(texture.reflectanceAndRoughness, unitChannel) &&
           std::ranges::all_of(std::span(texture.emissionAndGloss).first<3>(), finiteRadiance) &&
           unitChannel(texture.emissionAndGloss[3]);
}

std::optional<std::uint32_t> assignTexture(VoxelTerrain& terrain, VoxelTextureSlots& slots,
                                           const VoxelMaterial& material) {
    const auto& [reflectanceAndRoughness, emissionAndGloss] = material.texture;
    const auto [first, last] = slots.equal_range(material.textureIdentifier);
    for (auto match = first; match != last; ++match) {
        const auto firstChannel = terrain.materialTexels.begin() + match->second * channelsPerMaterial;
        if (std::equal(reflectanceAndRoughness.begin(), reflectanceAndRoughness.end(), firstChannel) &&
            std::equal(emissionAndGloss.begin(), emissionAndGloss.end(), firstChannel + ChannelsPerVoxelTexel)) {
            return match->second;
        }
    }

    const auto slot = terrain.materialTexels.size() / channelsPerMaterial;
    if (slot >= MaximumVoxelMaterials) {
        return std::nullopt;
    }
    terrain.materialTexels.insert(terrain.materialTexels.end(), reflectanceAndRoughness.begin(),
                                  reflectanceAndRoughness.end());
    terrain.materialTexels.insert(terrain.materialTexels.end(), emissionAndGloss.begin(), emissionAndGloss.end());
    return slots.emplace(material.textureIdentifier, static_cast<std::uint32_t>(slot))->second;
}

void addExposedFaces(VoxelTerrain& terrain, const Voxel& voxel, std::uint32_t textureSlot) {
    const auto lower = localCorner(voxel.index, terrain.origin);
    for (std::uint32_t faceOrdinal = 0; faceOrdinal < facesByOrdinal.size(); ++faceOrdinal) {
        if (hasFace(voxel, facesByOrdinal[faceOrdinal])) {
            terrain.faces.push_back({lower, (textureSlot << VoxelFaceBits) | faceOrdinal});
        }
    }
}

void finishAtlas(VoxelTerrain& terrain) {
    constexpr auto channelsPerRow = VoxelTextureWidth * ChannelsPerVoxelTexel;
    terrain.materialTextureHeight =
        static_cast<std::uint32_t>((terrain.materialTexels.size() + channelsPerRow - 1) / channelsPerRow);
    terrain.materialTexels.resize(terrain.materialTextureHeight * channelsPerRow);
}
} // namespace derivean::render
