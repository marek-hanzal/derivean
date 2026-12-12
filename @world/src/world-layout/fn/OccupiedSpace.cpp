#include "world-layout/fn/OccupiedSpace.hpp"

#include "world-grid/fn/Panel.hpp"
#include <algorithm>
#include <span>

namespace derivean::world {

PatchPlanes patchPlanes(const MaterialLayout& layout, const MaterialPatch& patch, Vector3Double center) {
    const auto local = framePosition(layout, center);
    PatchPlanes result{};
    for (unsigned axis = 0; axis < 3; ++axis) {
        result[2 * axis] = {scaleVector(layout.axes[axis], -1.), local[axis] - patch.boundsMeters.lower[axis]};
        result[2 * axis + 1] = {layout.axes[axis], patch.boundsMeters.upper[axis] - local[axis]};
    }
    return result;
}

namespace {
using namespace intersection;

// Integrate on the shorter length scale. A distant probe origin causes
// cancellation between opposite faces of a small inclusion.
double occupiedVolume(const WorldGrid& grid, const MaterialLayout& layout, const MaterialPatch& patch,
                      const MetricCube& cube, VolumeAddress root, const ContactWindow& window,
                      std::span<const CutPlane> walls) {
    if (patch.edgeMeters < cube.edgeMeters) {
        const auto local = enclosingCube(layout, patch);
        auto inside = cellWindow(grid, local, root);
        if (root.block != centerBlock && !inside.lower) {
            return 0.;
        }
        const auto offset = subtractVectors(local.centerMeters, cube.centerMeters);
        for (auto plane : window.planes) {
            plane.distanceMeters -= computeDotProduct(offset, plane.normal);
            restrictWindow(inside, plane);
        }
        for (const auto& wall : patchPlanes(layout, patch, local.centerMeters)) {
            restrictWindow(inside, wall);
        }
        return windowVolume(inside, local);
    }
    auto inside = window;
    for (const auto& wall : walls) {
        restrictWindow(inside, wall);
    }
    return windowVolume(inside, cube);
}

bool split(std::vector<SpatialPiece>& pieces, const MaterialInventory& inventory, const MetricCube& cube,
           std::span<const CutPlane> walls, PartPatchAddress address, const MaterialView& view) {
    const double roundoff =
        256. * std::numeric_limits<double>::epsilon() * cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const auto count = pieces.size();
    for (std::size_t index = 0; index < count; ++index) {
        auto& candidate = pieces[index];
        const bool empty = candidate.fill ? candidate.fill->ordinals.empty() : view.state == MaterialState::Empty;
        if (candidate.moving || !empty) {
            continue;
        }
        if (walls.empty()) {
            candidate.moving = address;
            continue;
        }
        // Opposed planes from a previous split can rule out a slab without another volume integral.
        if (std::ranges::any_of(candidate.boundaries, [&](const CutPlane& boundary) {
                for (const auto& wall : walls) {
                    if (boundary.distanceMeters <= -wall.distanceMeters &&
                        boundary.normal.coordinateX == -wall.normal.coordinateX &&
                        boundary.normal.coordinateY == -wall.normal.coordinateY &&
                        boundary.normal.coordinateZ == -wall.normal.coordinateZ) {
                        return true;
                    }
                }
                return false;
            })) {
            continue;
        }
        auto window = cellWindow(*inventory.grid, cube, view.owner);
        clipPiece(window, inventory, cube, pieces[index]);
        const auto& layout = inventory.movingParts.at(address.part).layout;
        const auto overlap =
            occupiedVolume(*inventory.grid, layout, layout.patches.at(address.patch), cube, view.owner, window, walls);
        if (!std::isfinite(overlap) || overlap < -roundoff) {
            return false;
        }
        if (overlap <= 0.) {
            continue;
        }

        // Peel off the exterior of each half-space once. Only the common interior
        // belongs to the moving portion. Holes retain their own contents.
        auto remainder = std::move(pieces[index]);
        remainder.completeCubicMeters = 0.;
        for (const auto& wall : walls) {
            auto exterior = window;
            const CutPlane opposite{scaleVector(wall.normal, -1.), -wall.distanceMeters};
            restrictWindow(exterior, opposite);
            const auto outside = windowVolume(exterior, cube);
            if (!std::isfinite(outside) || outside < -roundoff) {
                return false;
            }
            if (outside > 0.) {
                auto piece = remainder;
                piece.boundaries.push_back(opposite);
                piece.completeCubicMeters = outside;
                pieces.push_back(std::move(piece));
            }
            restrictWindow(window, wall);
            remainder.boundaries.push_back(wall);
        }
        remainder.moving = address;
        remainder.completeCubicMeters = overlap;
        pieces[index] = std::move(remainder);
    }
    return true;
}
} // namespace

bool includeParts(std::vector<SpatialPiece>& pieces, const MaterialInventory& inventory, const MaterialView& view,
                  const MetricCube& cube) {
    const auto found = inventory.partIndex.find(view.owner);
    if (found == inventory.partIndex.end()) {
        return true;
    }
    for (const auto& address : found->second) {
        const auto& layout = inventory.movingParts.at(address.part).layout;
        auto walls = patchPlanes(layout, layout.patches.at(address.patch), cube.centerMeters);
        std::size_t active = 0;
        bool disjoint = false;
        for (const auto& wall : walls) {
            double extent = 0.;
            for (const auto& direction : cube.axes) {
                extent += std::abs(computeDotProduct(direction, wall.normal));
            }
            const auto reach = cube.edgeMeters * (0.5 * extent + projectionRoundoff);
            if (wall.distanceMeters < -reach) {
                disjoint = true;
                break;
            }
            if (wall.distanceMeters <= reach) {
                walls[active++] = wall;
            }
        }
        if (!disjoint && !split(pieces, inventory, cube, std::span{walls}.first(active), address, view)) {
            return false;
        }
    }
    return true;
}
} // namespace derivean::world
