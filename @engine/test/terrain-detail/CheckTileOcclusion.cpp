#include "CheckTileOcclusion.hpp"
#include "TerrainControls.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::engine::test::terrainChecks {
namespace {
using terrainDetail::SurfaceTile;
using terrainStream::TerrainFrame;
using voxelView::Ray;
constexpr auto infinity = std::numeric_limits<double>::infinity();

bool reaches(const Ray& ray, world::SpaceBox box, double limit) {
    double first = 0;
    for (auto axis : world::coordinateAxes) {
        const double lower = box.lowerMeters.*axis - ray.originMeters.*axis;
        const double upper = box.upperMeters.*axis - ray.originMeters.*axis;
        const double direction = ray.direction.*axis;
        if (direction == 0) {
            if (lower > 0 || upper < 0) {
                return false;
            }
        } else {
            const auto near = lower / direction;
            const auto far = upper / direction;
            first = std::max(first, std::min(near, far));
            limit = std::min(limit, std::max(near, far));
        }
    }
    return first <= limit;
}

// Intersect the actual six-bit exposed wall mask, including exits seen from inside a volume.
double hit(const Ray& ray, voxelGrid::VoxelIndex index, unsigned mask, double nearest) {
    const auto offset = world::subtractVectors(voxelGrid::voxelCornerMeters(index), ray.originMeters);
    constexpr double side = voxelGrid::VoxelEdgeMeters;
    for (unsigned face = 0; face < 6; ++face) {
        if (!(mask & (1U << face))) {
            continue;
        }
        const auto axis = world::coordinateAxes[face / 2];
        if (ray.direction.*axis == 0) {
            continue;
        }
        const auto distance = (offset.*axis + (face & 1U) * side) / (ray.direction.*axis);
        if (distance < 0 || distance >= nearest) {
            continue;
        }
        bool inside = true;
        for (auto other : world::coordinateAxes) {
            if (other != axis) {
                const auto transverse = distance * (ray.direction.*other) - offset.*other;
                inside &= transverse >= 0 && transverse <= side;
            }
        }
        if (inside) {
            nearest = distance;
        }
    }
    return nearest;
}

double firstWall(const Ray& ray, const SurfaceTile& tile, double limit) {
    const auto lower = tile.box.lower;
    for (const auto& cell : tile.geometry->cells) {
        const voxelGrid::VoxelIndex index{lower.coordinateX + cell.offsetX, lower.coordinateY + cell.offsetY,
                                          lower.coordinateZ + cell.offsetZ};
        limit = hit(ray, index, cell.exposedFaces, limit);
    }
    return limit;
}

bool hidden(const TerrainFrame& frame, const Ray& ray, double limit) {
    for (const auto& tile : frame.surface->tiles) {
        if (reaches(ray, voxelGrid::voxelSpaceBox(tile->box), limit) && firstWall(ray, *tile, limit) < limit) {
            return true;
        }
    }
    if (frame.nativeFrame) {
        for (const auto& entry : frame.nativeFrame->regions) {
            const auto& geometry = *entry.product->geometry;
            if (reaches(ray, voxelGrid::voxelSpaceBox(geometry.box), limit)) {
                for (const auto& voxel : geometry.voxels) {
                    if (voxel.exposedFaces && hit(ray, voxel.index, voxel.exposedFaces, limit) < limit) {
                        return true;
                    }
                }
            }
        }
    }
    return false;
}

std::array<int, 4> footprint(const camera::FlightView& view, const SurfaceTile& tile) {
    const auto box = voxelGrid::voxelSpaceBox(tile.box);
    const int width = static_cast<int>(view.viewport.widthPixels);
    const int height = static_cast<int>(view.viewport.heightPixels);
    std::array<int, 4> bounds{width, height, 0, 0};
    for (unsigned corner = 0; corner < 8; ++corner) {
        auto position = box.lowerMeters;
        for (unsigned axis = 0; axis < 3; ++axis) {
            if (corner & (1U << axis)) {
                const auto coordinate = world::coordinateAxes[axis];
                position.*coordinate = box.upperMeters.*coordinate;
            }
        }
        const auto clip = camera::clipPosition(view, position);
        require(clip.has_value(), "tile crossing the eye plane is outside the distant control");
        const auto column = (1 + clip->coordinateX) * width / 2;
        const auto row = (1 - clip->coordinateY) * height / 2;
        bounds[0] = std::min(bounds[0], static_cast<int>(std::floor(std::max(0., column))));
        bounds[1] = std::min(bounds[1], static_cast<int>(std::floor(std::max(0., row))));
        bounds[2] = std::max(bounds[2], static_cast<int>(std::ceil(std::min<double>(width, column))));
        bounds[3] = std::max(bounds[3], static_cast<int>(std::ceil(std::min<double>(height, row))));
    }
    return bounds;
}
} // namespace

std::size_t checkTileOcclusion(const TerrainFrame& frame, const SurfaceTile& candidate) {
    const auto [left, top, right, bottom] = footprint(frame.view, candidate);
    const auto box = voxelGrid::voxelSpaceBox(candidate.box);
    terrainDetail::Selection selection;
    selection.visibleRegions = frame.visibleRegions;
    std::size_t projected = 0, passed = 0, visible = 0;
    int minimumColumn = right, minimumRow = bottom, maximumColumn = -1, maximumRow = -1;
    for (int row = top; row < bottom; ++row) {
        for (int column = left; column < right; ++column) {
            const auto ray = checked(camera::pixelRay(frame.view, column, row));
            if (!reaches(ray, box, ray.maximumDistanceMeters)) {
                continue;
            }
            const auto distance = firstWall(ray, candidate, infinity);
            if (!std::isfinite(distance)) {
                continue;
            }
            ++projected;
            // CompositeFlightVoxel compares the nearest possible true interface against the
            // S01 depth. Both distances here are measured from the same near-plane ray origin.
            const auto exterior = selectedHit(*frame.coverage, selection, ray.originMeters, ray.direction);
            if (distance > exterior + std::numbers::sqrt3 * voxelGrid::VoxelEdgeMeters) {
                continue;
            }
            ++passed;
            if (!hidden(frame, ray, distance)) {
                minimumColumn = std::min(minimumColumn, column);
                minimumRow = std::min(minimumRow, row);
                maximumColumn = std::max(maximumColumn, column);
                maximumRow = std::max(maximumRow, row);
                ++visible;
            }
        }
    }
    const auto lower = candidate.box.lower;
    std::printf("tile (%lld,%lld,%lld) | projected %zu exterior %zu visible %zu | rectangle %d %d %dx%d\n",
                static_cast<long long>(lower.coordinateX), static_cast<long long>(lower.coordinateY),
                static_cast<long long>(lower.coordinateZ), projected, passed, visible, visible ? minimumColumn : -1,
                visible ? minimumRow : -1, visible ? maximumColumn - minimumColumn + 1 : 0,
                visible ? maximumRow - minimumRow + 1 : 0);
    return visible;
}
} // namespace derivean::engine::test::terrainChecks
