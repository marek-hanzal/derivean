#include "planet/service/LocalTerrainControl.hpp"

#include "planet-view/fn/PlanetView.hpp"
#include "planet/fn/LocalTerrainCrossing.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/fn/PlanetSource.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/schema/Frame.hpp"

namespace derivean::application {
namespace {
std::expected<engine::planetView::Reading, std::string> inspectVoxel(
    const engine::planetView::Source& source, const engine::voxelView::Ray& ray,
    const engine::voxelCollision::CollisionContact& contact, world::Vector3Double outwardDirection,
    const world::SurfaceCrossing* crossing) {
    engine::planetView::Selection site{.positionMeters = contact.positionMeters, .centerDirection = outwardDirection};
    if (crossing) {
        site.positionMeters = crossing->positionMeters;
        site.surfaceRay = engine::planetView::Ray{ray.originMeters, ray.direction};
        site.anchorMeters = crossing->positionMeters;
    }
    return engine::planetView::inspect(source, site);
}
} // namespace

void LocalTerrainControl::clearSelection() {
    if (!flight_) {
        discardFlightPick();
    }
    selection_.reset();
    reading_.reset();
    selectionChanged_ = true;
}

LocalTerrainControl::Result LocalTerrainControl::pick(const Frame& frame, const engine::voxelView::Ray& ray,
                                                      const LocalTerrainFrame* presented) {
    if (!frame || !frame->terrain || !frame->terrain->collision || (!frame->flight && !frame->projection)) {
        return std::unexpected("Local terrain is unavailable.");
    }
    // A prepared flight can replace the native window before the desktop submits its image.
    const bool current = frame->terrain == complete_;
    const bool displayed = frame.get() == presented && frame->flight && flight_ &&
                           frame->flight->revision.runIdentity == flight_->revision.runIdentity;
    if (!camera_ || frame->selectionIdentity != selectionIdentity_ || (!current && !displayed)) {
        return std::unexpected("The local terrain view has changed. Wait for the next image.");
    }
    const auto result = readLocalTerrainRay(*frame, ray);
    if (!result.matter) {
        return std::unexpected(result.matter.error());
    }
    // A pick can precede both completion of a different window and its eventual submission.
    // Keep an immutable response for the displayed eye, independently of the worker's next frame.
    const auto record = [&](std::optional<engine::voxelCollision::CollisionContact> contact,
                            std::optional<engine::planetView::Reading> reading) {
        if (displayed) {
            auto picked = std::make_shared<LocalTerrainFrame>(*frame);
            picked->selection = contact;
            picked->reading = reading;
            pendingFlightPick_ = std::move(picked);
        }
        if (current) {
            selection_ = contact;
            reading_ = std::move(reading);
            selectionChanged_ = true;
        }
    };
    const auto& hit = result.selection;
    if (!hit.contact) {
        const bool missed = hit.status == engine::voxelCollision::CollisionStatus::clear || result.collision.contact;
        if (frame->flight || missed) {
            record({}, {});
        }
        return std::unexpected(missed ? "No visible voxel at that location."
                                      : "The local matter intersection is unavailable.");
    }

    const auto outward = frame->flight ? frame->flight->outward : camera_->outwardDirection;
    const auto& crossings = result.matter->crossings;
    const world::SurfaceCrossing* crossing = nullptr;
    if (frame->flight) {
        // The composite has accepted this native wall. Anchor the physical reading at the
        // same first interface as the screen query, even if a grazing wall precedes it.
        if (!crossings.empty() && crossings.front().distanceMeters <= ray.maximumDistanceMeters) {
            crossing = &crossings.front();
        }
    } else {
        const auto corner = engine::voxelGrid::voxelCornerMeters(hit.contact->voxel);
        crossing = findLocalTerrainCrossing(crossings, corner, ray.maximumDistanceMeters);
    }
    auto reading = inspectVoxel(planetSource(*frame->snapshot), ray, *hit.contact, outward, crossing);
    if (!reading) {
        return std::unexpected(reading.error());
    }
    record(hit.contact, std::move(*reading));
    return {};
}
} // namespace derivean::application
