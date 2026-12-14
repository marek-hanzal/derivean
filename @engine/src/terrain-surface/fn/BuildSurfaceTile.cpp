#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "terrain-surface/fn/ProjectPlane.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include "voxel-grid/fn/UniqueVolumePoint.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <bit>
#include <limits>
#include <stdexcept>

namespace derivean::engine::terrainDetail {
namespace {
std::expected<void, std::string> appendNative(const SurfaceTile& tile, SurfaceGeometry& projection,
                                              std::stop_token cancellation) {
    const auto geometry = voxelGrid::buildGeometry(tile.source.matter, tile.box);
    if (!geometry) {
        return std::unexpected(geometry.error());
    }
    for (const auto& voxel : (*geometry)->voxels) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Native surface projection cancelled");
        }
        if (!voxel.exposedFaces) {
            continue;
        }
        const auto exposures = voxelGrid::exposedContributions(**geometry, voxel);
        if (exposures.empty() || exposures.size() > std::numeric_limits<std::uint16_t>::max() ||
            exposures.size() > std::numeric_limits<std::uint32_t>::max() - projection.exposures.size()) {
            return std::unexpected("Missing or excessive S09b exposure records");
        }
        const auto point = voxelGrid::uniqueVolumePoint(voxelGrid::volumeContributions(**geometry, voxel));
        const auto lower = tile.box.lower;
        projection.cells.push_back({static_cast<std::uint8_t>(voxel.index.coordinateX - lower.coordinateX),
                                    static_cast<std::uint8_t>(voxel.index.coordinateY - lower.coordinateY),
                                    static_cast<std::uint8_t>(voxel.index.coordinateZ - lower.coordinateZ),
                                    voxel.exposedFaces, static_cast<std::uint32_t>(projection.exposures.size()),
                                    static_cast<std::uint16_t>(exposures.size()), surfaceVolumePointPlusOne(point)});
        projection.exposures.append_range(exposures);
    }
    return {};
}
} // namespace

std::expected<SurfaceTile, std::string> buildSurfaceTile(const Coverage& coverage, voxelGrid::VoxelIndex lower,
                                                         std::stop_token cancellation) try {
    const auto& source = coverage.source;
    if (!source.matter || !source.matter->fields || !source.material ||
        source.matter->fields->revision != source.revision.revision ||
        source.matter->fields->extents.size() > maximumSourcePoints ||
        !source.material->belongsTo(source.matter->fields)) {
        return std::unexpected("Surface tile requires the committed terrain source");
    }
    for (const auto coordinate : {lower.coordinateX, lower.coordinateY, lower.coordinateZ}) {
        if (coordinate % surfaceEdgeVoxels != 0 ||
            coordinate > std::numeric_limits<std::int64_t>::max() - surfaceEdgeVoxels) {
            return std::unexpected("Invalid surface tile origin");
        }
    }
    const voxelGrid::VoxelBox box{lower,
                                  {lower.coordinateX + surfaceEdgeVoxels, lower.coordinateY + surfaceEdgeVoxels,
                                   lower.coordinateZ + surfaceEdgeVoxels}};
    if (!voxelGrid::validGeometryBox(box) || cancellation.stop_requested()) {
        return std::unexpected("Invalid or cancelled surface tile");
    }
    auto projection = std::make_shared<SurfaceGeometry>();
    SurfaceTile tile{source, box, projection};
    const auto resolved = projectPlane(tile, *projection, cancellation);
    if (!resolved) {
        return std::unexpected(resolved.error());
    }
    if (!*resolved) {
        if (auto result = appendNative(tile, *projection, cancellation); !result) {
            return std::unexpected(result.error());
        }
    }
    for (const auto& cell : projection->cells) {
        tile.faceCount += std::popcount(cell.exposedFaces);
    }
    tile.storageBytes = sizeof(SurfaceTile) + sizeof(SurfaceGeometry) +
                        projection->cells.capacity() * sizeof(SurfaceCell) +
                        projection->exposures.capacity() * sizeof(voxelGrid::ExposedContribution) +
                        projection->connectedOffsets.capacity() * sizeof(std::uint32_t) +
                        projection->connectedPoints.capacity() * sizeof(std::uint16_t);
    return tile;
} catch (const std::bad_alloc&) {
    return std::unexpected("Terrain surface allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Terrain surface storage capacity exceeded");
}
} // namespace derivean::engine::terrainDetail
