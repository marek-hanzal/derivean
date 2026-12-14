#include "voxel-grid/fn/VoxelGrid.hpp"
#include "local-matter/fn/ReadLocalMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include <array>
#include <limits>
#include <map>

namespace derivean::engine::voxelGrid {
namespace {
constexpr double VoxelCubicMeters = VoxelEdgeMeters * VoxelEdgeMeters * VoxelEdgeMeters;
constexpr double OccupancyTieCubicMeters = 32 * std::numeric_limits<double>::epsilon() * VoxelCubicMeters;
constexpr std::array faces{VoxelFace::negativeX, VoxelFace::positiveX, VoxelFace::negativeY,
                           VoxelFace::positiveY, VoxelFace::negativeZ, VoxelFace::positiveZ};

bool occupied(std::span<const world::VolumeContribution> contributions) {
    world::CompensatedSum volume;
    for (const auto& contribution : contributions) {
        world::accumulate(volume, contribution.occupiedCubicMeters);
    }
    // A half-filled cell is occupied, including roundoff around symmetric intersections.
    return world::combined(volume) >= 0.5 * VoxelCubicMeters - OccupancyTieCubicMeters;
}

std::array<VoxelIndex, faces.size()> faceNeighbors(VoxelIndex index) {
    const auto [coordinateX, coordinateY, coordinateZ] = index;
    return {{{coordinateX - 1, coordinateY, coordinateZ},
             {coordinateX + 1, coordinateY, coordinateZ},
             {coordinateX, coordinateY - 1, coordinateZ},
             {coordinateX, coordinateY + 1, coordinateZ},
             {coordinateX, coordinateY, coordinateZ - 1},
             {coordinateX, coordinateY, coordinateZ + 1}}};
}

std::expected<std::uint8_t, std::string> exposedFaces(const world::LocalMatter& matter, const Geometry& geometry,
                                                      VoxelIndex index) {
    std::uint8_t result = 0;
    const auto neighbors = faceNeighbors(index);
    for (std::size_t face = 0; face < faces.size(); ++face) {
        const auto neighbor = neighbors[face];
        if (containsVoxel(geometry.box, neighbor)) {
            if (findVoxel(geometry, neighbor)) {
                continue;
            }
        } else {
            // Outside the box only a face neighbour of a retained voxel can change its outline.
            const auto contributions = world::readLocalVolume(matter, singleVoxelSpaceBox(neighbor));
            if (!contributions) {
                return std::unexpected(contributions.error());
            }
            if (occupied(*contributions)) {
                continue;
            }
        }
        result |= static_cast<std::uint8_t>(faces[face]);
    }
    return result;
}

std::expected<std::vector<ExposedContribution>, std::string> displayedExposure(const world::LocalMatter& matter,
                                                                               const Voxel& voxel) {
    const auto sourceBox = singleVoxelSpaceBox(voxel.index);
    auto exposure = world::readLocalExposure(matter, sourceBox);
    if (!exposure || !exposure->empty()) {
        return exposure;
    }
    // A full cell can border a discarded partial cell which contains the actual interface.
    std::map<std::uint32_t, world::CompensatedSum> areaByPoint;
    const auto neighbors = faceNeighbors(voxel.index);
    for (std::size_t face = 0; face < faces.size(); ++face) {
        if (!hasFace(voxel, faces[face])) {
            continue;
        }
        const auto neighborExposure =
            world::readConnectedLocalExposure(matter, sourceBox, singleVoxelSpaceBox(neighbors[face]));
        if (!neighborExposure) {
            return std::unexpected(neighborExposure.error());
        }
        for (const auto& contribution : *neighborExposure) {
            world::accumulate(areaByPoint[contribution.point], contribution.areaSquareMeters);
        }
    }
    for (const auto& [point, area] : areaByPoint) {
        exposure->push_back({point, world::combined(area)});
    }
    if (exposure->empty()) {
        return std::unexpected("exposed voxel has no source interface in its cell or across its exposed faces");
    }
    return exposure;
}
} // namespace

std::expected<GeometryView, std::string> buildGeometry(const world::MatterView& matter, VoxelBox box) {
    if (!matter) {
        return std::unexpected("voxel geometry requires committed matter");
    }
    if (!validGeometryBox(box)) {
        return std::unexpected("voxel geometry requires positive bounded extents and exact halo coordinates");
    }
    const auto halo = haloBox(box);
    auto localMatter = world::prepareLocalMatter(matter, voxelSpaceBox(halo));
    if (!localMatter) {
        return std::unexpected(localMatter.error());
    }
    auto geometry = std::make_shared<Geometry>();
    geometry->matter = matter;
    geometry->box = box;
    geometry->voxelIndices.resize(voxelCount(box));
    for (auto coordinateZ = box.lower.coordinateZ; coordinateZ < box.upper.coordinateZ; ++coordinateZ) {
        for (auto coordinateY = box.lower.coordinateY; coordinateY < box.upper.coordinateY; ++coordinateY) {
            for (auto coordinateX = box.lower.coordinateX; coordinateX < box.upper.coordinateX; ++coordinateX) {
                const VoxelIndex index{coordinateX, coordinateY, coordinateZ};
                const auto contributions = world::readLocalVolume(*localMatter, singleVoxelSpaceBox(index));
                if (!contributions) {
                    return std::unexpected(contributions.error());
                }
                if (!occupied(*contributions)) {
                    continue;
                }
                geometry->voxelIndices[voxelOffset(box, index)] =
                    static_cast<std::uint32_t>(geometry->voxels.size() + 1);
                geometry->voxels.push_back({index, 0, geometry->volumeContributions.size(), contributions->size()});
                geometry->volumeContributions.append_range(*contributions);
            }
        }
    }
    for (auto& voxel : geometry->voxels) {
        const auto visible = exposedFaces(*localMatter, *geometry, voxel.index);
        if (!visible) {
            return std::unexpected(visible.error());
        }
        voxel.exposedFaces = *visible;
        if (voxel.exposedFaces == 0) {
            continue;
        }
        const auto exposure = displayedExposure(*localMatter, voxel);
        if (!exposure) {
            return std::unexpected(exposure.error());
        }
        voxel.exposedContributionOffset = geometry->exposedContributions.size();
        voxel.exposedContributionCount = exposure->size();
        geometry->exposedContributions.append_range(*exposure);
    }
    return geometry;
}

const Voxel* findVoxel(const Geometry& geometry, VoxelIndex index) {
    if (!containsVoxel(geometry.box, index)) {
        return nullptr;
    }
    const auto stored = geometry.voxelIndices[voxelOffset(geometry.box, index)];
    return stored == 0 ? nullptr : &geometry.voxels[stored - 1];
}

std::span<const world::VolumeContribution> volumeContributions(const Geometry& geometry, const Voxel& voxel) {
    return std::span{geometry.volumeContributions}.subspan(voxel.volumeContributionOffset,
                                                           voxel.volumeContributionCount);
}

std::span<const ExposedContribution> exposedContributions(const Geometry& geometry, const Voxel& voxel) {
    return std::span{geometry.exposedContributions}.subspan(voxel.exposedContributionOffset,
                                                            voxel.exposedContributionCount);
}
} // namespace derivean::engine::voxelGrid
