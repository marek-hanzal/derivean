#include "local-matter/fn/ReadLocalMatter.hpp"
#include "local-intersection/fn/IntersectLocalMatter.hpp"
#include "local-matter/schema/LocalMatterRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-exposure/fn/MatterExposure.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <new>
#include <stdexcept>

namespace derivean::world {
namespace {
bool validSubBox(const LocalMatter& matter, SpaceBox box) {
    return matter && validBox(box) && containsBox(matter->bounds, box) &&
           validBox(relativeBox(box, matter->bounds.lowerMeters));
}
} // namespace

std::expected<LocalMatter, std::string> prepareLocalMatter(const MatterView& view, SpaceBox region) try {
    if (!view || !validBox(region)) {
        return std::unexpected("local matter requires a committed state and a finite positive box");
    }
    auto matter = std::make_shared<LocalMatterRegion>();
    matter->view = view;
    matter->bounds = region;
    const auto& extents = view->fields->extents;
    for (const auto point : candidates(*view, closedIndexSearch(region))) {
        const auto bounds = volumeBounds(extents[point]);
        if (boxesOverlap(bounds, region, true)) {
            matter->volumes.push_back(localMatterVolume(point, extents[point], bounds, region.lowerMeters));
        }
    }
    matter->boundary = localMatterBoundary(matter->volumes, region);
    return matter;
} catch (const std::bad_alloc&) {
    return std::unexpected("local matter allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("local matter capacity exceeded");
}

std::expected<std::vector<VolumeContribution>, std::string> readLocalVolume(const LocalMatter& matter,
                                                                            SpaceBox box) try {
    if (!validSubBox(matter, box)) {
        return std::unexpected("volume query requires a finite positive box within the prepared matter region");
    }
    std::vector<VolumeContribution> contributions;
    const auto localBox = relativeBox(box, matter->bounds.lowerMeters);
    const auto& extents = matter->view->fields->extents;
    for (const auto& volume : matter->volumes) {
        const double occupied = intersectLocalMatter(volume, extents[volume.point], box, localBox);
        if (occupied == 0) {
            continue;
        }
        const double fraction = occupied / volume.cubicMeters;
        if (!std::isfinite(fraction) || fraction <= 0) {
            return std::unexpected("unrepresentable local intersection fraction");
        }
        contributions.push_back({volume.point, occupied, fraction});
    }
    return contributions;
} catch (const std::bad_alloc&) {
    return std::unexpected("local volume allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("local volume capacity exceeded");
}

std::expected<std::vector<ExposedMatterContribution>, std::string> readLocalExposure(const LocalMatter& matter,
                                                                                     SpaceBox box) try {
    if (!validSubBox(matter, box)) {
        return std::unexpected("exposure query requires a finite positive box within the prepared matter region");
    }
    std::vector<ExposedMatterContribution> contributions;
    const auto localBox = relativeBox(box, matter->bounds.lowerMeters);
    CompensatedSum area;
    for (const auto& surface : matter->boundary.exposed) {
        const double exposed = clippedExposure(surface, box, localBox);
        if (exposed <= 0) {
            continue;
        }
        if (contributions.empty() || surface.point != contributions.back().point) {
            area = {};
            contributions.push_back({surface.point, 0});
        }
        accumulate(area, exposed);
        contributions.back().areaSquareMeters = combined(area);
        if (!std::isfinite(contributions.back().areaSquareMeters)) {
            return std::unexpected("unrepresentable exposed matter area");
        }
    }
    return contributions;
} catch (const std::bad_alloc&) {
    return std::unexpected("local exposure allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("local exposure capacity exceeded");
}
} // namespace derivean::world
