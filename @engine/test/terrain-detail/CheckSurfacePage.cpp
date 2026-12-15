#include "CheckSurfacePage.hpp"
#include "TerrainControls.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include "voxel-grid/fn/UniqueVolumePoint.hpp"
#include "voxel-grid/schema/VoxelFace.hpp"
#include <cstring>
#include <limits>
#include <span>

namespace derivean::engine::test::terrainChecks {
namespace {
using terrainDetail::packSurfaceFace;
using terrainDetail::surfacePageOrigin;
using voxelGrid::VoxelFace;
using voxelGrid::VoxelIndex;
constexpr std::array faces{VoxelFace::negativeX, VoxelFace::positiveX, VoxelFace::negativeY,
                           VoxelFace::positiveY, VoxelFace::negativeZ, VoxelFace::positiveZ};

bool matches(std::uint32_t word, VoxelIndex page, VoxelIndex index, VoxelFace face, std::uint32_t slot) {
    // Independent mixed-radix decode with the CPU face enumeration, without the encoder masks.
    const VoxelIndex decoded{page.coordinateX + word % 64, page.coordinateY + (word / 64) % 64,
                             page.coordinateZ + (word / 4096) % 64};
    const auto ordinal = (word / 262144) % 8;
    return index == decoded && ordinal < faces.size() && faces[ordinal] == face && word / 2097152 == slot;
}
} // namespace

void checkSurfacePage() {
    using terrainDetail::surfaceAtlasBytes;
    using terrainDetail::surfaceAtlasHeight;
    using terrainDetail::surfaceAtlasWidth;
    require(surfaceAtlasBytes(0) == 0 && surfaceAtlasWidth(113, 7) == 256 && surfaceAtlasHeight(113, 7) == 1 &&
                surfaceAtlasBytes(113, 7) == 4096 && surfaceAtlasWidth(113, 8) == 512 &&
                surfaceAtlasBytes(113, 8) == 8192 && surfaceAtlasBytes(2048, 3) == 81920 &&
                surfaceAtlasHeight(2049) == 10,
            "incorrect atlas dimensions");
    using terrainDetail::surfaceVolumePointPlusOne;
    using voxelGrid::uniqueVolumePoint;
    constexpr std::array volumes{world::VolumeContribution{0, 0, 0}, world::VolumeContribution{16383, 0.001, 1},
                                 world::VolumeContribution{0, 0.0001, 1}};
    const auto parts = std::span(volumes);
    require(!uniqueVolumePoint({}) && !uniqueVolumePoint(parts.first(1)) && !uniqueVolumePoint(parts) &&
                uniqueVolumePoint(parts.first(2)) == 16383 && uniqueVolumePoint(parts.last(1)) == 0,
            "a mixed or empty cell acquired a unique owner");
    require(surfaceVolumePointPlusOne(std::nullopt) == 0 && surfaceVolumePointPlusOne(0) == 1 &&
                surfaceVolumePointPlusOne(16383) == 16384 && surfaceVolumePointPlusOne(16384) == 0 &&
                surfaceVolumePointPlusOne(std::numeric_limits<std::uint32_t>::max()) == 0,
            "invalid or absent volume owner aliased a valid point");
    terrainDetail::SurfaceGeometry geometry;
    require(terrainDetail::surfaceTextureBound(geometry) == 0, "empty tile reserved a texture");
    for (unsigned index = 0; index < 2048; ++index) {
        geometry.cells.push_back({static_cast<std::uint8_t>(index % 32), static_cast<std::uint8_t>((index / 32) % 32),
                                  static_cast<std::uint8_t>(index / 1024), 1, 0, 1, 1});
    }
    geometry.exposures.push_back({0, 1});
    require(terrainDetail::canShareSurfaceSlot(geometry), "one valid owner needs only one slot");
    const auto single = terrainDetail::surfaceTextureBound(geometry);
    geometry.connectedOffsets = {0, 3};
    geometry.connectedPoints = {2, 0, 16383, 3, 5, 6, 8};
    auto& exception = geometry.cells.back();
    exception.volumePointPlusOne = terrainDetail::surfacePointListBit;
    require(terrainDetail::surfaceExtraChannels(geometry) == 7 &&
                std::ranges::equal(terrainDetail::surfaceVolumePoints(geometry, exception), std::array{0, 16383}) &&
                terrainDetail::surfaceVolumePoints(geometry, geometry.cells.front()).empty() &&
                !terrainDetail::canShareSurfaceSlot(geometry),
            "exception lost its endpoints or shared a singleton slot");
    ++exception.volumePointPlusOne;
    require(std::ranges::equal(terrainDetail::surfaceVolumePoints(geometry, exception), std::array{5, 6, 8}),
            "exception address did not resolve its own list");
    geometry.connectedPoints.pop_back();
    require(terrainDetail::surfaceVolumePoints(geometry, exception).empty(), "out-of-range exception produced points");
    geometry.connectedPoints.clear();
    geometry.connectedOffsets.clear();
    geometry.cells.back().volumePointPlusOne = 0;
    require(terrainDetail::surfaceTextureBound(geometry) > 1, "shared appearance hid a mixed volume sentinel");
    for (std::size_t index = 0; index < geometry.cells.size(); ++index) {
        geometry.cells[index].volumePointPlusOne = static_cast<std::uint16_t>(index + 1);
    }
    require(!terrainDetail::canShareSurfaceSlot(geometry), "different origins illegally share a slot");
    const auto mixed = terrainDetail::surfaceTextureBound(geometry);
    require(single == 1 && mixed == 2048 && terrainDetail::surfaceFaceStrideBytes(mixed) == 4 &&
                terrainDetail::surfaceFaceStrideBytes(mixed + single) == 16,
            "a new neighbour with a different material did not widen the page");
    constexpr auto low = std::numeric_limits<std::int64_t>::min();
    constexpr auto high = std::numeric_limits<std::int64_t>::max();
    constexpr VoxelIndex page{low, -64, high - 63};
    require(surfacePageOrigin({low, -1, high}) == page, "inconsistent signed page origin");
    for (const auto slot : {0U, 1U, 255U, 256U, 1023U, 1024U, 2047U}) {
        for (std::uint32_t ordinal = 0; ordinal < faces.size(); ++ordinal) {
            for (std::int64_t offset = 0; offset < 64; ++offset) {
                const VoxelIndex index{low + offset, -1 - offset, high - (offset * 13) % 64};
                const auto word = packSurfaceFace(page, index, ordinal, slot);
                require(word && matches(*word, page, index, faces[ordinal], slot), "surface page round trip failed");
            }
        }
    }
    require(!packSurfaceFace(page, {high, -1, high}, 0, 0) && !packSurfaceFace(page, {low, 0, high}, 0, 0) &&
                !packSurfaceFace(page, {low, -1, high - 64}, 0, 0) && !packSurfaceFace({1, 0, 0}, {1, 0, 0}, 0, 0) &&
                !packSurfaceFace(page, page, 6, 0) && !packSurfaceFace(page, page, 0, 2048),
            "invalid page, coordinate, face or material was truncated");
}

void checkSurfaceWords(VoxelIndex page, const terrainDetail::SurfaceTile& tile,
                       std::pmr::vector<std::uint32_t>& packed) {
    const auto lower = tile.box.lower;
    const auto column = static_cast<unsigned>(lower.coordinateX - page.coordinateX);
    const auto row = static_cast<unsigned>(lower.coordinateY - page.coordinateY);
    const auto layer = static_cast<unsigned>(lower.coordinateZ - page.coordinateZ);
    // Stress all eight page octants and the high bits of the material slot.
    const auto slot = 2047U - (column / 32 + row / 16 + layer / 8);
    const auto first = packed.size();
    const auto position = [lower](const auto& cell) {
        return VoxelIndex{lower.coordinateX + cell.offsetX, lower.coordinateY + cell.offsetY,
                          lower.coordinateZ + cell.offsetZ};
    };
    for (const auto& cell : tile.geometry->cells) {
        for (std::uint32_t ordinal = 0; ordinal < faces.size(); ++ordinal) {
            if (cell.exposedFaces & (1U << ordinal)) {
                const auto word = packSurfaceFace(page, position(cell), ordinal, slot);
                require(word.has_value(), "valid wall rejected by surface packing");
                packed.push_back(*word);
            }
        }
    }
    auto bytes = std::as_bytes(std::span(packed).subspan(first));
    require(bytes.size() == tile.faceCount * 4, "packed face stride changed");
    for (const auto& cell : tile.geometry->cells) {
        for (const auto face : faces) {
            if (cell.exposedFaces & static_cast<unsigned>(face)) {
                std::uint32_t word;
                require(bytes.size() >= sizeof(word), "short surface payload");
                std::memcpy(&word, bytes.data(), sizeof(word));
                require(matches(word, page, position(cell), face, slot), "packed face or material changed");
                bytes = bytes.subspan(sizeof(word));
            }
        }
    }
    require(bytes.empty(), "trailing surface payload");
}
} // namespace derivean::engine::test::terrainChecks
