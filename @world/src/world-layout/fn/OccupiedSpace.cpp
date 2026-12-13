#include "world-layout/fn/OccupiedSpace.hpp"
#include "world-layout/fn/MaterialWindow.hpp"

#include "world-cut/fn/CarriedCut.hpp"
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
           std::span<const CutPlane> walls, std::optional<PartPatchAddress> address, const MaterialView& view,
           const MaterialInsert* insert = nullptr) {
    const double roundoff =
        256. * std::numeric_limits<double>::epsilon() * cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const auto count = pieces.size();
    for (std::size_t index = 0; index < count; ++index) {
        auto& candidate = pieces[index];
        const auto* fill = candidate.replacement ? candidate.replacement : candidate.fill;
        const bool empty = fill ? fill->ordinals.empty() : view.state == MaterialState::Empty;
        if (candidate.moving || candidate.stratumOrdinal.value_or(0) ||
            (insert ? candidate.replacement != nullptr : !empty)) {
            continue;
        }
        const auto assign = [&](SpatialPiece& piece) {
            piece.moving = address;
            piece.replacement = insert ? &insert->fill : nullptr;
        };
        if (walls.empty()) {
            assign(candidate);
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
        auto window = materialWindow(inventory, cube, view.owner);
        clipPiece(window, inventory, cube, pieces[index]);
        double overlap{};
        if (insert) {
            auto inside = window;
            for (const auto& wall : walls) {
                restrictWindow(inside, wall);
            }
            overlap = windowVolume(inside, cube);
        } else {
            const auto& layout = inventory.movingParts.at(address->part).layout;
            overlap = occupiedVolume(*inventory.grid, layout, layout.patches.at(address->patch), cube, view.owner,
                                     window, walls);
        }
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
        assign(remainder);
        remainder.completeCubicMeters = overlap;
        pieces[index] = std::move(remainder);
    }
    return true;
}

void subdivide(std::vector<SpatialPiece>& pieces, const CarriedCut& cut, const MaterialFrame& frame,
               const MetricCube& probe, const MaterialFill& other, const auto& matches) {
    const auto count = pieces.size();
    for (std::size_t index = 0; index < count; ++index) {
        auto& piece = pieces[index];
        if (!matches(piece)) {
            continue;
        }
        piece.completeCubicMeters = 0.;
        piece.cut = positionedCut(cut, frame, probe.centerMeters);
        piece.interface = &cut;
        auto second = piece;
        second.replacement = &other;
        second.cut->inside = !piece.cut->inside;
        pieces.push_back(std::move(second));
    }
}
} // namespace

bool includeInserts(std::vector<SpatialPiece>& pieces, const MaterialInventory& inventory, const MaterialView& view,
                    const MetricCube& cube) {
    const auto found = inventory.layouts.find(view.owner);
    if (found == inventory.layouts.end()) {
        return true;
    }
    for (const auto& insert : found->second.inserts) {
        const auto& box = insert.cube;
        const auto offset = subtractVectors(box.centerMeters, cube.centerMeters);
        if (computeVectorLength(offset) > box.edgeMeters + cube.edgeMeters) {
            continue;
        }
        PatchPlanes walls;
        std::size_t count = 0;
        for (auto axis : box.axes) {
            const auto distance = computeDotProduct(axis, offset);
            walls[count++] = {axis, .5 * box.edgeMeters + distance};
            walls[count++] = {scaleVector(axis, -1.), .5 * box.edgeMeters - distance};
        }
        if (!split(pieces, inventory, cube, walls, {}, view, &insert)) {
            return false;
        }
        if (insert.cut) {
            subdivide(pieces, *insert.cut, {box.centerMeters, box.axes}, cube, insert.other, [&](const auto& piece) {
                return piece.replacement == &insert.fill;
            });
        }
    }
    return true;
}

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
        if (disjoint) {
            continue;
        }
        if (!split(pieces, inventory, cube, std::span{walls}.first(active), address, view)) {
            return false;
        }
        const auto& patch = layout.patches.at(address.patch);
        if (patch.cut) {
            subdivide(pieces, *patch.cut, {enclosingCube(layout, patch).centerMeters, layout.axes}, cube, patch.other,
                      [&](const auto& piece) {
                          return piece.moving == address;
                      });
        }
    }
    return true;
}
} // namespace derivean::world
