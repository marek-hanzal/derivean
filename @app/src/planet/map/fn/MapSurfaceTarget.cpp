#include "planet/map/fn/MapSurfaceTarget.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {
std::expected<void, std::string> validateMapSurfaceTarget(const MapSurfaceTarget& target,
                                                          const engine::planetRun::Status& current) {
    if (!current.snapshot || target.boundary.runIdentity != current.runIdentity ||
        target.boundary != engine::planetRun::describeRevision(*current.snapshot)) {
        return std::unexpected("The selected planet boundary has changed.");
    }
    const auto& ray = target.pickRay;
    const auto reading = world::readSurfaceRay(current.snapshot->sample->matter, ray.originMeters, ray.direction);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    if (reading->crossings.empty() || !reading->crossings.front().entering ||
        reading->crossings.front().positionMeters != target.positionMeters ||
        target.freeSideDirection != world::scaleVector(ray.direction, -1)) {
        return std::unexpected("The target is not the first exposed surface on the selected ray.");
    }
    return {};
}

std::expected<MapSurfaceTarget, std::string> requestMapSurfaceTarget(const PlanetFrame& displayed,
                                                                     const engine::planetRun::Status& current) {
    const auto& selection = displayed.view.selection;
    if (!displayed.mapObserver || !displayed.status.snapshot || displayed.status.snapshot != current.snapshot ||
        displayed.status.runIdentity != current.runIdentity || !displayed.projection || displayed.view.section ||
        !displayed.projection->marker || !selection || !selection->surfaceRay ||
        selection->anchorMeters != selection->positionMeters) {
        return std::unexpected("Select a visible surface on the globe first.");
    }
    const auto& ray = *selection->surfaceRay;
    MapSurfaceTarget target{engine::planetRun::describeRevision(*displayed.status.snapshot), selection->positionMeters,
                            world::scaleVector(ray.direction, -1), ray};
    if (auto validated = validateMapSurfaceTarget(target, current); !validated) {
        return std::unexpected(validated.error());
    }
    return target;
}
} // namespace derivean::application
