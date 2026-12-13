#include "world-strata/fn/Strata.hpp"

#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/SectorVolume.hpp"
#include "world-volume/fn/Volume.hpp"
#include <limits>
#include <numeric>

namespace derivean::world {
namespace {

// Van Oosterom & Strackee (1983), see docs/credits.md. Both triangles of the
// projected rectangle have the same unnormalised determinant. Factor it
// before normalisation so a very thin strip keeps its solid angle.
double rectangleSolidAngle(const VolumeBounds& bounds) {
    const auto& lower = bounds.lower;
    const auto& upper = bounds.upper;
    const double determinant = (upper[0] - lower[0]) * (upper[1] - lower[1]);
    const Vector3Double first{lower[0], lower[1], 1.};
    const Vector3Double opposite{upper[0], upper[1], 1.};
    const double firstLength = computeVectorLength(first);
    const double oppositeLength = computeVectorLength(opposite);
    const auto triangle = [&](Vector3Double corner) {
        const double denominator =
            (firstLength * oppositeLength + computeDotProduct(first, opposite)) * computeVectorLength(corner) +
            computeDotProduct(first, corner) * oppositeLength + computeDotProduct(opposite, corner) * firstLength;
        return 2. * std::atan2(determinant, denominator);
    };
    return triangle({lower[0], upper[1], 1.}) + triangle({upper[0], lower[1], 1.});
}

// Stop at adjacent representable positions, including a zero-width result
// when the physical stock is too thin to resolve at the face coordinate.
double cutPosition(const VolumeBounds& bounds, unsigned side, double volume) {
    const auto axis = side / 2;
    const bool positive = side % 2;
    const double angle = rectangleSolidAngle(bounds);
    auto slab = bounds;
    const auto enclosed = [&](double position) {
        (positive ? slab.lower : slab.upper)[axis] = position;
        return sectorVolumeCubicMeters(axis == 2 ? angle : rectangleSolidAngle(slab), slab.lower[2], slab.upper[2]);
    };
    double near = (positive ? bounds.upper : bounds.lower)[axis];
    double far = (positive ? bounds.lower : bounds.upper)[axis];
    for (;;) {
        const double middle = std::midpoint(near, far);
        if (middle == near || middle == far) {
            return std::abs(enclosed(near) - volume) <= std::abs(enclosed(far) - volume) ? near : far;
        }
        const auto measure = enclosed(middle);
        if (measure == volume) {
            return middle;
        }
        if (measure < volume) {
            near = middle;
        } else {
            far = middle;
        }
    }
}

bool validHost(const MaterialView& view) {
    if (!view.inventory || !view.inventory->grid || view.state != MaterialState::Separate || view.portions.empty() ||
        view.portions.front().entrySide != 6 || !surfaceSide(*view.inventory->grid, view.owner)) {
        return false;
    }
    const auto layout = view.inventory->layouts.find(view.owner);
    if (layout != view.inventory->layouts.end() &&
        (!layout->second.patches.empty() || layout->second.supportCubicMeters.size() != view.portions.size())) {
        return false;
    }
    // A second original portion has no inferred position. Only an explicit
    // insert can locate it, and an arrival cannot occupy the insert as well.
    for (std::size_t ordinal = 1; ordinal < view.portions.size(); ++ordinal) {
        const auto refers = [ordinal](const MaterialFill& fill) {
            return std::ranges::find(fill.ordinals, ordinal) != fill.ordinals.end();
        };
        const bool inserted = layout != view.inventory->layouts.end() &&
                              std::ranges::any_of(layout->second.inserts, [&](const MaterialInsert& insert) {
                                  return refers(insert.fill) || refers(insert.other);
                              });
        if (inserted == isAdvected(view.portions[ordinal])) {
            return false;
        }
    }
    return portionSupportCubicMeters(*view.inventory, {view.owner, 0}) > 0.;
}

// The host envelope is a rectangle in panel coordinates times a radial
// interval. If a point lies outside it, the entire slice from some face
// to the point is incoming material. Bound each slice from below using
// min/max of r² and (1 + x² + y²)^(-3/2), with both angular coordinates
// in [-1,1]. The caller has already checked fixed inserts.
bool insideHost(const MaterialView& view, Vector3Double positionMeters, double radius) {
    const auto& inventory = *view.inventory;
    double incomingVolume = 0.;
    for (std::size_t ordinal = 1; ordinal < view.portions.size(); ++ordinal) {
        if (isAdvected(view.portions[ordinal])) {
            const double support = portionSupportCubicMeters(inventory, {view.owner, ordinal});
            if (!(support > 0.)) {
                return false;
            }
            incomingVolume += support;
        }
    }
    const double total =
        volumeCubicMeters(*inventory.grid, view.owner) + surfaceVolumeChangeCubicMeters(inventory, view.owner);
    const double fraction = incomingVolume / total;
    const auto bounds = sphericalBounds(*view.inventory, view.owner);
    const auto axes = frameAxes(view.owner.block);
    const double scale = projectAxis(positionMeters, axes[2]);
    const double radialRatio = bounds.upper[2] / bounds.lower[2];
    double smallest = 1.;
    double roundoff = projectionRoundoff * view.portions.size();
    for (unsigned axis = 0; axis < 3; ++axis) {
        const double ratio = axis == 2 ? radialRatio * radialRatio : 3. * std::sqrt(3.);
        const auto coordinate = axis == 2 ? radius : projectAxis(positionMeters, axes[axis]) / scale;
        const double width = bounds.upper[axis] - bounds.lower[axis];
        const double distance = std::min(coordinate - bounds.lower[axis], bounds.upper[axis] - coordinate);
        smallest = std::min(smallest, distance / (width * ratio));
        // At most two rounded envelope faces per axis. Uncertain queries
        // take the exact same cuts as the metric voxel path.
        roundoff += 2. * projectionRoundoff * ratio * (axis == 2 ? bounds.upper[axis] : 1.) / width;
    }
    return smallest > fraction + roundoff;
}

} // namespace

VolumeBounds sphericalBounds(const MaterialInventory& inventory, VolumeAddress root) {
    const auto& grid = *inventory.grid;
    auto bounds = metricBounds(grid, root.block, volumeBounds(root));
    const auto interval = root.root[2] - grid.transitionIntervals;
    bounds.lower[2] = grid.sphericalRadiiMeters[interval] + radialDisplacementMeters(inventory, root, false);
    bounds.upper[2] = grid.sphericalRadiiMeters[interval + 1] + radialDisplacementMeters(inventory, root, true);
    return bounds;
}

std::optional<std::vector<MaterialStratum>> materialStrata(const MaterialView& view) {
    std::vector<MaterialStratum> strata;
    if (std::ranges::none_of(view.portions, isAdvected)) {
        return strata;
    }
    if (!validHost(view)) {
        return {};
    }
    const auto& inventory = *view.inventory;
    auto remaining = sphericalBounds(inventory, view.owner);
    strata.reserve(view.portions.size());
    for (unsigned side : {4u, 5u, 0u, 1u, 2u, 3u}) {
        const auto initial = remaining;
        const auto axis = side / 2;
        double volume = 0.;
        for (std::size_t ordinal = view.portions.size() - 1; ordinal > 0; --ordinal) {
            if (view.portions[ordinal].entrySide != side) {
                continue;
            }
            const double support = portionSupportCubicMeters(inventory, {view.owner, ordinal});
            if (!(support > 0.) || !std::isfinite(support)) {
                return {};
            }
            // Accumulate before rounding the coordinate so adjacent unresolved
            // portions do not repeatedly discard the same fractional width.
            volume += support;
            auto slab = remaining;
            auto& front = (side % 2 ? remaining.upper : remaining.lower)[axis];
            const auto position = cutPosition(initial, side, volume);
            // The panel ray is (across, up, 1). Resolve its displacement
            // at unit scale even when a component happens to be zero. A
            // tiny tangent must not occlude the adjacent root's wall.
            if (axis == 2 || std::abs(position - front) >= std::numeric_limits<double>::epsilon()) {
                front = position;
            }
            (side % 2 ? slab.lower : slab.upper)[axis] = front;
            strata.push_back({ordinal, slab});
        }
    }
    strata.push_back({0, remaining});
    return strata;
}

std::optional<std::size_t> stratumAtPoint(const MaterialView& view, Vector3Double positionMeters) {
    if (!validHost(view)) {
        return {};
    }
    const double radius = computeVectorLength(positionMeters);
    if (insideHost(view, positionMeters, radius)) {
        return 0;
    }
    const auto strata = materialStrata(view);
    if (!strata) {
        return {};
    }
    // Each cut peels one side from the remaining host. As for grid roots,
    // a point on an internal wall belongs to the greater coordinate.
    const auto axes = frameAxes(view.owner.block);
    for (const auto& stratum : *strata) {
        if (!stratum.ordinal) {
            return 0;
        }
        const auto side = view.portions[stratum.ordinal].entrySide;
        const auto axis = side / 2;
        const auto& bounds = stratum.bounds;
        if (bounds.upper[axis] == bounds.lower[axis]) {
            continue;
        }
        const auto cut = (side % 2 ? bounds.lower : bounds.upper)[axis];
        const double difference =
            axis == 2 ? radius - cut
                      : std::fma(-cut, projectAxis(positionMeters, axes[2]), projectAxis(positionMeters, axes[axis]));
        if (side % 2 ? difference >= 0. : difference < 0.) {
            return stratum.ordinal;
        }
    }
    return {};
}
} // namespace derivean::world
