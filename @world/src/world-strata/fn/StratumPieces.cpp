#include "world-strata/fn/StratumPieces.hpp"

#include "world-layout/fn/MaterialWindow.hpp"
#include "world-strata/fn/Strata.hpp"

namespace derivean::world {
namespace {

CutPlane angularPlane(const MetricCube& cube, std::uint32_t block, unsigned side, double tangent) {
    const auto axes = frameAxes(block);
    const auto axis = side / 2;
    const auto sign = side % 2 ? 1. : -1.;
    const auto distance =
        std::fma(tangent, projectAxis(cube.centerMeters, axes[2]), -projectAxis(cube.centerMeters, axes[axis]));
    const auto normal = orientVector(block, axis == 0 ? 1. : 0., axis == 1 ? 1. : 0., -tangent);
    const double length = computeVectorLength(normal);
    return {scaleVector(normal, sign / length), sign * distance / length};
}

std::optional<intersection::RadialCut> radialLimit(const WorldGrid& grid, const MetricCube& cube, VolumeAddress root,
                                                   double radius) {
    const double reference = grid.sphericalRadiiMeters[root.root[2] - grid.transitionIntervals];
    return intersection::radialCut(grid, cube, frameAxes(root.block)[2], root.root[2], radius - reference);
}

// Leave the root's own walls to materialWindow. Descendants only add internal
// limits. The same oriented plane is shared exactly by opposite neighbours.
bool restrictToStratum(SpatialPiece& piece, const WorldGrid& grid, const MetricCube& cube,
                       const MaterialStratum& stratum, const VolumeBounds& whole) {
    const auto& bounds = stratum.bounds;
    const double reach = std::sqrt(3.) * .5 * cube.edgeMeters;
    piece.stratumOrdinal = stratum.ordinal;
    for (unsigned side = 0; side < 6; ++side) {
        const auto axis = side / 2;
        if (bounds.lower[axis] >= bounds.upper[axis]) {
            return false;
        }
        const auto position = (side % 2 ? bounds.upper : bounds.lower)[axis];
        if (position == (side % 2 ? whole.upper : whole.lower)[axis]) {
            continue;
        }
        if (axis < 2) {
            const auto plane = angularPlane(cube, piece.root.block, side, position);
            if (plane.distanceMeters < -reach) {
                return false;
            }
            if (plane.distanceMeters <= reach) {
                piece.boundaries.push_back(plane);
            }
        } else {
            const auto cut = radialLimit(grid, cube, piece.root, position);
            if (side == 4 ? !cut : cut && !cut->sphereMeters) {
                return false;
            }
            if (cut && cut->sphereMeters) {
                piece.radialLimitsMeters[side % 2] = position;
            }
        }
    }
    return true;
}

} // namespace

void clipRadialLimits(ContactWindow& window, const MaterialInventory& inventory, const MetricCube& cube,
                      const SpatialPiece& piece) {
    // At a vertical contact the two columns can have different displaced
    // faces. Keep the intersection of both radial intervals.
    const auto [lower, upper] = piece.radialLimitsMeters;
    if (lower && (!window.lower || lower > window.lower->sphereMeters)) {
        window.lower = radialLimit(*inventory.grid, cube, piece.root, lower);
    }
    if (upper && (!window.upper || upper < window.upper->sphereMeters)) {
        window.upper = radialLimit(*inventory.grid, cube, piece.root, upper);
    }
}

bool includeStrata(std::vector<SpatialPiece>& pieces, const MaterialView& view, const MetricCube& cube) {
    const auto strata = materialStrata(view);
    if (!strata) {
        return false;
    }
    if (strata->empty()) {
        return true;
    }
    const auto whole = sphericalBounds(*view.inventory, view.owner);
    auto background = std::move(pieces.front());
    pieces.clear();
    for (const auto& stratum : *strata) {
        auto piece = background;
        if (restrictToStratum(piece, *view.inventory->grid, cube, stratum, whole)) {
            pieces.push_back(std::move(piece));
        }
    }
    return !pieces.empty();
}

bool strataClearOfInserts(const MaterialView& view) {
    if (!view.inventory || !view.inventory->grid) {
        return false;
    }
    const auto& inventory = *view.inventory;
    const auto layout = inventory.layouts.find(view.owner);
    if (layout == inventory.layouts.end() || layout->second.inserts.empty()) {
        return true;
    }
    const auto strata = materialStrata(view);
    if (!strata || strata->empty()) {
        return strata.has_value();
    }
    const auto whole = sphericalBounds(inventory, view.owner);
    for (const auto& insert : layout->second.inserts) {
        const auto& cube = insert.cube;
        for (const auto& stratum : *strata) {
            SpatialPiece piece{view.owner, {}};
            if (!stratum.ordinal || !restrictToStratum(piece, *inventory.grid, cube, stratum, whole)) {
                continue;
            }
            auto window = materialWindow(inventory, cube, view.owner);
            clipPiece(window, inventory, cube, piece);
            const auto overlap = intersection::windowVolume(window, cube);
            const double roundoff =
                256. * std::numeric_limits<double>::epsilon() * cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
            if (!(overlap >= -roundoff && overlap <= 0.)) {
                return false;
            }
        }
    }
    return true;
}
} // namespace derivean::world
