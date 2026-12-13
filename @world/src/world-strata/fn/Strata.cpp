#include "world-strata/fn/Strata.hpp"

#include "world-body/fn/Ownership.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-material/fn/TransportedStock.hpp"
#include "world-strata/fn/FaceStrata.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Volume.hpp"

namespace derivean::world {
namespace {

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

// Only a promoted host sharing its face with a different radial donor
// changes the ordinary cutting order. Single-band turnover is unchanged.
std::optional<unsigned> sharedHostSide(const MaterialView& view) {
    const auto& host = view.portions.front();
    if (host.throughSide < 4 && std::ranges::any_of(
                                    view.portions.subspan(1),
                                    [&](const MaterialPortion& portion) {
                                        return portion.entrySide == host.throughSide &&
                                               portion.entryRadialIndex != host.entryRadialIndex;
                                    })) {
        return host.throughSide;
    }
    return {};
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
    auto remaining = sphericalBounds(*view.inventory, view.owner);
    strata.reserve(view.portions.size());
    const auto shared = sharedHostSide(view);
    for (unsigned side : {4u, 5u, 0u, 1u, 2u, 3u}) {
        if (side != shared && !appendFaceStrata(view, side, remaining, strata)) {
            return {};
        }
    }
    if (shared && !appendFaceStrata(view, *shared, remaining, strata)) {
        return {};
    }
    strata.push_back({0, remaining});
    return strata;
}

std::optional<std::size_t> stratumAtPoint(const MaterialView& view, Vector3Double positionMeters) {
    if (!validHost(view)) {
        return {};
    }
    const double radius = computeVectorLength(positionMeters);
    if (!sharedHostSide(view) && insideHost(view, positionMeters, radius)) {
        return 0;
    }
    const auto strata = materialStrata(view);
    if (!strata) {
        return {};
    }
    // Each cut peels one side from the remaining host. As for grid roots,
    // a point on an internal wall belongs to the greater coordinate.
    const auto axes = frameAxes(view.owner.block);
    const auto whole = sphericalBounds(*view.inventory, view.owner);
    for (const auto& stratum : *strata) {
        if (!stratum.ordinal) {
            return 0;
        }
        const auto side = view.portions[stratum.ordinal].entrySide;
        const auto axis = side / 2;
        const auto& bounds = stratum.bounds;
        // Preserve the root locator's boundary convention. Only radial
        // cuts internal to this column can exclude an angular donor band.
        if (bounds.upper[axis] == bounds.lower[axis] || bounds.lower[2] == bounds.upper[2] ||
            (axis != 2 && ((bounds.lower[2] > whole.lower[2] && radius < bounds.lower[2]) ||
                           (bounds.upper[2] < whole.upper[2] && radius >= bounds.upper[2])))) {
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
