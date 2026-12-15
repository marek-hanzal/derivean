#include "voxel-render/fn/VoxelAtlas.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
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

bool sameOwner(const VoxelTextureSlots& slots, std::uint32_t slot, std::int32_t owner,
               std::span<const std::uint16_t> connected) {
    const auto recorded = slots.owners[slot];
    if (connected.empty()) {
        return recorded == owner;
    }
    if (recorded >= 0) {
        return false;
    }
    const auto list = std::span(slots.connected).subspan(static_cast<std::size_t>(-recorded - 1));
    return list[0] == connected.size() && std::ranges::equal(list.subspan(1, list[0]), connected);
}

} // namespace

std::expected<VoxelMaterialTexture, std::string> surfaceMaterial(
    SurfaceMaterials& materials, std::uint32_t point,
    std::span<const simulation::thermodynamics::ThermodynamicState> states) {
    if (const auto found = materials.find(point); found != materials.end()) {
        return found->second;
    }
    // One S01 point supplies the entire patch. Its positive area cancels from the component ranking.
    const engine::voxelGrid::ExposedContribution contribution{point, 1};
    const auto selected = selectVoxelMaterial({&contribution, 1}, states);
    if (!selected) {
        return std::unexpected(selected.error());
    }
    if (!*selected || !validTexture((**selected).texture)) {
        return std::unexpected("An exposed surface requires a finite optical material");
    }
    return materials.emplace(point, (**selected).texture).first->second;
}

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
                                           const VoxelMaterial& material,
                                           std::optional<std::uint32_t> volumePointPlusOne,
                                           std::span<const std::uint16_t> connected) {
    static_assert(engine::terrainDetail::maximumSourcePoints <= std::numeric_limits<std::uint16_t>::max());
    static_assert(MaximumVoxelMaterials * channelsPerMaterial <= (1U << 24));
    const auto point = material.sourcePoint;
    // A neighbouring voxel may supply the texture. A local layer is only a
    // witness if the optical source contributes physical volume here.
    if (!volumePointPlusOne || !std::ranges::binary_search(connected, point)) {
        connected = {};
    }
    const std::int32_t owner = volumePointPlusOne == point + 1U ? static_cast<std::int32_t>(point + 1U) : 0;
    const auto key = material.textureIdentifier ^
                     (connected.empty() ? static_cast<std::uint32_t>(owner) : (1U << 16U) + connected.front());
    const auto& [reflectanceAndRoughness, emissionAndGloss] = material.texture;
    const auto [first, last] = slots.byTexture.equal_range(key);
    for (auto match = first; match != last; ++match) {
        if (volumePointPlusOne.has_value() && !sameOwner(slots, match->second, owner, connected)) {
            continue;
        }
        const auto firstChannel = terrain.materialTexels.begin() + match->second * channelsPerMaterial;
        if (std::equal(reflectanceAndRoughness.begin(), reflectanceAndRoughness.end(), firstChannel) &&
            std::equal(emissionAndGloss.begin(), emissionAndGloss.end(), firstChannel + ChannelsPerVoxelTexel)) {
            return match->second;
        }
    }

    const auto slot = terrain.materialTexels.size() / channelsPerMaterial;
    constexpr auto capacityChannels = MaximumVoxelMaterials * channelsPerMaterial;
    const auto extra = connected.empty() ? 0 : connected.size() + 1;
    if (connected.size() > engine::terrainDetail::maximumSourcePoints ||
        (slot + 1) * (channelsPerMaterial + volumePointPlusOne.has_value()) + slots.connected.size() + extra >
            capacityChannels) {
        return std::nullopt;
    }
    terrain.materialTexels.insert(terrain.materialTexels.end(), reflectanceAndRoughness.begin(),
                                  reflectanceAndRoughness.end());
    terrain.materialTexels.insert(terrain.materialTexels.end(), emissionAndGloss.begin(), emissionAndGloss.end());
    if (!connected.empty()) {
        slots.owners.push_back(-1 - static_cast<std::int32_t>(slots.connected.size()));
        slots.connected.push_back(static_cast<std::uint16_t>(connected.size()));
        slots.connected.append_range(connected);
    } else if (volumePointPlusOne.has_value()) {
        slots.owners.push_back(owner);
    }
    return slots.byTexture.emplace(key, static_cast<std::uint32_t>(slot))->second;
}

void addExposedFaces(VoxelTerrain& terrain, const Voxel& voxel, std::uint32_t textureSlot) {
    includeReceiver(terrain, voxel.index);
    const auto lower = localCorner(voxel.index, terrain.origin);
    for (std::uint32_t faceOrdinal = 0; faceOrdinal < facesByOrdinal.size(); ++faceOrdinal) {
        if (hasFace(voxel, facesByOrdinal[faceOrdinal])) {
            terrain.faces.push_back({lower, (textureSlot << VoxelFaceBits) | faceOrdinal});
        }
    }
}

void finishAtlas(VoxelTerrain& terrain, const VoxelTextureSlots& slots) {
    const auto channelsPerRow = terrain.materialTextureWidth * ChannelsPerVoxelTexel;
    terrain.materialTextureHeight = static_cast<std::uint32_t>(
        (terrain.materialTexels.size() + slots.owners.size() + slots.connected.size() + channelsPerRow - 1) /
        channelsPerRow);
    terrain.materialTexels.resize(terrain.materialTextureHeight * channelsPerRow);
    // Keep the two optical texels unchanged. Owner words grow backward from the
    // end of the last row, using otherwise unused padding when it fits.
    const auto count = static_cast<std::int32_t>(slots.owners.size());
    const auto owners = std::ranges::transform(slots.owners, terrain.materialTexels.rbegin(), [count](auto owner) {
        return static_cast<float>(owner < 0 ? owner - count : owner);
    });
    std::ranges::copy(slots.connected, owners.out);
}
} // namespace derivean::render
