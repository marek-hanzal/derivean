#include "world-layout/fn/Pieces.hpp"
#include "world-strata/fn/StratumPieces.hpp"

namespace derivean::world {
namespace {

VolumeBounds enclosingBounds(const MaterialLayout& layout, const MetricCube& cube) {
    const auto center = framePosition(layout, cube.centerMeters);
    VolumeBounds result;
    for (unsigned axis = 0; axis < 3; ++axis) {
        double extent = 0.;
        for (auto direction : cube.axes) {
            extent += std::abs(computeDotProduct(direction, layout.axes[axis]));
        }
        const double half = 0.5 * cube.edgeMeters * extent;
        result.lower[axis] = center[axis] - half;
        result.upper[axis] = center[axis] + half;
    }
    return result;
}

bool enclosed(const MaterialLayout& layout, const MetricCube& cube, const MaterialPatch& patch) {
    const auto center = framePosition(layout, cube.centerMeters);
    for (auto direction : cube.axes) {
        double lower = 0., upper = 0.;
        for (unsigned axis = 0; axis < 3; ++axis) {
            const double projection = computeDotProduct(direction, layout.axes[axis]);
            const double first = projection * (patch.boundsMeters.lower[axis] - center[axis]);
            const double last = projection * (patch.boundsMeters.upper[axis] - center[axis]);
            lower += std::min(first, last);
            upper += std::max(first, last);
        }
        if (std::max(-lower, upper) > .5 * cube.edgeMeters) {
            return false;
        }
    }
    return true;
}

void insertPatch(std::vector<SpatialPiece>& pieces, SpatialPiece placed) {
    const auto count = pieces.size();
    bool removed = false;
    for (std::size_t index = 0; index < count; ++index) {
        auto remainder = pieces[index];
        auto overlap = remainder.bounds;
        bool disjoint = false;
        for (unsigned axis = 0; axis < 3; ++axis) {
            overlap.lower[axis] = std::max(overlap.lower[axis], placed.bounds.lower[axis]);
            overlap.upper[axis] = std::min(overlap.upper[axis], placed.bounds.upper[axis]);
            disjoint |= overlap.lower[axis] >= overlap.upper[axis];
        }
        if (disjoint) {
            continue;
        }
        // Peel off slabs only where this patch overlaps the remaining background.
        for (unsigned axis = 0; axis < 3; ++axis) {
            if (remainder.bounds.lower[axis] < overlap.lower[axis]) {
                pieces.push_back(remainder);
                pieces.back().bounds.upper[axis] = overlap.lower[axis];
                remainder.bounds.lower[axis] = overlap.lower[axis];
            }
            if (remainder.bounds.upper[axis] > overlap.upper[axis]) {
                pieces.push_back(remainder);
                pieces.back().bounds.lower[axis] = overlap.upper[axis];
                remainder.bounds.upper[axis] = overlap.upper[axis];
            }
        }
        pieces[index].fill = nullptr;
        removed = true;
    }
    if (removed) {
        std::erase_if(pieces, [](const auto& piece) {
            return !piece.fill;
        });
        pieces.push_back(placed);
    }
}

} // namespace

std::vector<SpatialPiece> piecesIn(const MaterialInventory& inventory, VolumeAddress root, const MetricCube& cube) {
    const auto found = inventory.layouts.find(root);
    if (found == inventory.layouts.end()) {
        return {{root, {}}};
    }
    const auto& layout = found->second;
    std::vector<SpatialPiece> pieces{{root, enclosingBounds(layout, cube), &layout.background}};
    for (const auto& patch : layout.patches) {
        SpatialPiece placed{root, enclosingBounds(layout, cube), &patch.fill};
        for (unsigned axis = 0; axis < 3; ++axis) {
            placed.bounds.lower[axis] = std::max(placed.bounds.lower[axis], patch.boundsMeters.lower[axis]);
            placed.bounds.upper[axis] = std::min(placed.bounds.upper[axis], patch.boundsMeters.upper[axis]);
        }
        if (enclosed(layout, cube, patch)) {
            placed.completeCubicMeters = patch.occupiedCubicMeters;
        }
        insertPatch(pieces, placed);
    }
    return pieces;
}

void clipPiece(ContactWindow& window, const MaterialInventory& inventory, const MetricCube& cube,
               const SpatialPiece& piece) {
    if (piece.stratumOrdinal) {
        clipRadialLimits(window, inventory, cube, piece);
    }
    if (piece.cut) {
        window.cuts.push_back(*piece.cut);
    }
    for (const auto& plane : piece.boundaries) {
        intersection::restrictWindow(window, plane);
    }
    for (const auto& plane : piece.separators) {
        intersection::restrictWindow(window, plane);
    }
    if (!piece.fill) {
        return;
    }
    const auto& layout = inventory.layouts.at(piece.root);
    const auto center = framePosition(layout, cube.centerMeters);
    const auto extent = enclosingBounds(layout, cube);
    for (unsigned axis = 0; axis < 3; ++axis) {
        if (piece.bounds.lower[axis] > extent.lower[axis]) {
            intersection::restrictWindow(
                window, {scaleVector(layout.axes[axis], -1.), center[axis] - piece.bounds.lower[axis]});
        }
        if (piece.bounds.upper[axis] < extent.upper[axis]) {
            intersection::restrictWindow(window, {layout.axes[axis], piece.bounds.upper[axis] - center[axis]});
        }
    }
}

std::optional<CutPlane> touchingPlane(const MaterialLayout& layout, const MetricCube& cube, const SpatialPiece& first,
                                      const SpatialPiece& second) {
    std::optional<CutPlane> result;
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double low = std::max(first.bounds.lower[axis], second.bounds.lower[axis]);
        const double high = std::min(first.bounds.upper[axis], second.bounds.upper[axis]);
        if (low > high || (low == high && result)) {
            return {};
        }
        if (low == high) {
            const double sign = first.bounds.upper[axis] == low ? 1. : -1.;
            result = CutPlane{scaleVector(layout.axes[axis], sign),
                              sign * (low - framePosition(layout, cube.centerMeters)[axis])};
        }
    }
    return result;
}
} // namespace derivean::world
