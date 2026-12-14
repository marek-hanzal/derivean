#include "map/MapBoundary.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet/map/fn/MapMarker.hpp"
#include "planet/map/fn/MapSurfaceTarget.hpp"
#include "ui/Player.hpp"
#include "voxel-view/schema/Projection.hpp"

namespace derivean::application::test {
namespace {
namespace archive = engine::planetRestoration;

PlanetControl::Frame submit(PlanetControl& planet) {
    auto frame = planet.prepare().value();
    require(planet.publish(frame).has_value(), "map frame rejected");
    return frame;
}

engine::planetRun::Status paused(PlanetControl& planet, std::uint64_t step) {
    const auto deadline = SDL_GetTicks() + 30000;
    while (SDL_GetTicks() < deadline) {
        auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
            require(status.snapshot->sample->time.step == step, "unexpected physical step during map visit");
            return status;
        }
        SDL_Delay(2);
    }
    throw std::runtime_error("physical step timed out during map visit");
}

void verifyTarget(const PlanetFrame& frame, const MapSurfaceTarget& target) {
    require(frame.selection && target.positionMeters == frame.selection->positionMeters &&
                target.freeSideDirection == frame.projection->camera.towardCamera,
            "surface target did not preserve the position or approach side of the central ray");
    auto wrong = target;
    wrong.freeSideDirection = target.pickRay.direction;
    require(!validateMapSurfaceTarget(wrong, frame.status), "accepted the occupied side");
    wrong = target;
    wrong.positionMeters.coordinateZ += 0.125;
    require(!validateMapSurfaceTarget(wrong, frame.status), "accepted a shifted crossing");
    const auto restored = archive::decode(archive::encode(frame.status).value(), frame.status.runIdentity).value();
    require(restored.runIdentity != frame.status.runIdentity && restored.origin == target.boundary &&
                !validateMapSurfaceTarget(target, restored) && !requestMapSurfaceTarget(frame, restored),
            "restoring the exact archived revision retained the original map target");

    // Rebuild every physical input to a fresh globe pick from the restored publication.
    const auto source = planetSource(*restored.snapshot);
    PlanetFrame fresh;
    fresh.status = restored;
    fresh.viewport = frame.viewport;
    fresh.aspectRatio = frame.aspectRatio;
    fresh.mapObserver = frame.mapObserver;
    fresh.view = frame.view;
    fresh.view.selection.reset();
    fresh.view.selection = engine::planetView::pick(source, fresh.view, fresh.aspectRatio, 0.5, 0.5).value();
    fresh.projection = engine::planetView::project(source, fresh.view, fresh.aspectRatio).value();
    fresh.selection = engine::planetView::inspect(source, *fresh.view.selection).value();
    const auto requested = requestMapSurfaceTarget(fresh, restored);
    require(requested && requested->positionMeters == target.positionMeters &&
                requested->boundary.runIdentity == restored.runIdentity &&
                requested->boundary.revision == target.boundary.revision &&
                requested->boundary.time == target.boundary.time && validateMapSurfaceTarget(*requested, restored) &&
                !validateMapSurfaceTarget(*requested, frame.status),
            "a reselected archived site did not acquire the new run identity");
}
} // namespace

void verifyMapBoundary() {
    const engine::planetRun::Configuration configuration{42, 0, 14'415'511'680'000'000, 0};
    PlanetControl planet;
    PlanetControl control;
    planet.start(configuration).value();
    control.start(configuration).value();
    const auto initial = paused(planet, 0);
    const auto reference = paused(control, 0);
    require(!planet.toggleMap(), "map opened without a submitted camera");
    submit(planet);
    planet.pick(0.5, 0.5).value();
    planet.enterLocalTerrain().value();
    const auto local = submit(planet);
    planet.orbitLocalTerrain(0.35, -0.5).value();
    planet.zoomLocalTerrain(1.25).value();
    planet.toggleMap().value();
    require(!planet.publish(local) && !planet.pick(0.5, 0.5), "stale local input reached the map");
    submit(planet);
    planet.pick(0.5, 0.5).value();
    const auto displayed = submit(planet);
    const auto target = requestMapSurfaceTarget(*displayed, planet.read()).value();
    verifyTarget(*displayed, target);
    require(archive::encode(planet.read()).value() == archive::encode(reference).value(),
            "a paused map visit changed the archived state");
    planet.advance(1).value();
    control.advance(1, reference.runIdentity, reference.snapshot->sample->matter->fields->revision).value();
    const auto during = submit(planet);
    require(during->mapObserver && during->projection &&
                during->projection->fields == during->status.snapshot->sample->matter->fields &&
                during->status.targetStep == 1,
            "map mixed boundaries or changed the requested interval");
    const auto next = paused(planet, 1);
    const auto changed = submit(planet);
    require(changed->status.snapshot == next.snapshot && next.snapshot != initial.snapshot &&
                !validateMapSurfaceTarget(target, next) && !requestMapSurfaceTarget(*displayed, next) &&
                changed->mapObserver->originMeters == displayed->mapObserver->originMeters &&
                changed->selection->positionMeters == target.positionMeters &&
                projectMapObserver(planetSource(*next.snapshot), *displayed->projection, *displayed->mapObserver)
                        .visibility == MapVisibility::unavailable,
            "a new revision retained a target or accepted a stale projection");
    planet.pick(0.5, 0.5).value();
    const auto refreshed = submit(planet);
    const auto picked = requestMapSurfaceTarget(*refreshed, next);
    require(picked && picked->boundary != target.boundary && validateMapSurfaceTarget(*picked, next),
            "a fresh surface pick on the new revision did not yield a current target");
    planet.toggleMap().value();
    require(planet.localTerrain()->projection->metersPerPixel == local->localTerrain->projection->metersPerPixel,
            "a pan before the first local draw would use the abandoned zoom");
    const auto resumed = submit(planet);
    require(resumed->localTerrain && resumed->localTerrain->focusMeters == local->localTerrain->focusMeters &&
                resumed->localTerrain->projection->towardCamera == local->localTerrain->projection->towardCamera &&
                resumed->localTerrain->requestedRevision == next.snapshot->sample->matter->fields->revision,
            "return did not request the original location at the current revision");
    planet.toggleMap().value();
    submit(planet);
    const auto comparison = paused(control, 1);
    require(archive::encode(next).value() == archive::encode(comparison).value(), "map changed step one");
    planet.advance(1).value();
    control.advance(1, comparison.runIdentity, comparison.snapshot->sample->matter->fields->revision).value();
    require(archive::encode(paused(planet, 2)).value() == archive::encode(paused(control, 2)).value(),
            "map changed the physical continuation");
    planet.toggleMap().value();
    const auto previousFocus = planet.localTerrain()->focusMeters;
    planet.panLocalTerrain(0.125, 0).value();
    require(planet.toggleMap().has_value(), "immediate map reopen rejected without a local submission");
    planet.toggleMap().value();
    require(planet.localTerrain()->focusMeters == previousFocus, "immediate reopen resumed an unsubmitted pan");
    planet.start(configuration).value();
    require(!planet.toggleMap() && !planet.mapActive() && !planet.localTerrainActive() && !planet.presented() &&
                !planet.view().selection && !validateMapSurfaceTarget(target, paused(planet, 0)),
            "replacement retained an observer, site, frame or move request");
}
} // namespace derivean::application::test
