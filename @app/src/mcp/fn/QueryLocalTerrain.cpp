#include "camera/fn/FlightProjection.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/DescribeVoxel.hpp"
#include "mcp/fn/LocalTerrainTools.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::application {
namespace {
using nlohmann::json;
namespace collision = engine::voxelCollision;
namespace inspection = engine::planetView;

const char* statusName(collision::CollisionStatus status) {
    using collision::CollisionStatus;
    switch (status) {
    case CollisionStatus::unavailable:
        return "unavailable";
    case CollisionStatus::clear:
        return "miss";
    case CollisionStatus::hit:
        return "hit";
    case CollisionStatus::invalid:
        return "invalid";
    }
    throw std::logic_error("Unknown local collision status");
}

json describeCollision(const collision::CollisionReading& reading, const char* representation) {
    auto data = reading.contact ? describeVoxelContact(*reading.contact) : json::object();
    data["status"] = statusName(reading.status);
    data["representation"] = representation;
    return data;
}

void addMatterIntersection(json& data, const engine::planetRun::Snapshot& snapshot, const engine::voxelView::Ray& ray) {
    const auto source = planetSource(snapshot);
    const auto matter = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
    if (!matter) {
        data["matter"] = {{"status", "unavailable"}, {"error", matter.error()}};
        return;
    }
    if (matter->crossings.empty() || matter->crossings.front().distanceMeters > ray.maximumDistanceMeters) {
        data["matter"] = {{"status", "miss"}};
        return;
    }
    const auto& crossing = matter->crossings.front();
    const auto& position = crossing.positionMeters;
    const auto radial = world::subtractVectors(position, source.reference.centerOfMassMeters);
    const auto reading =
        inspection::inspect(source, {position, inspection::Ray{ray.originMeters, ray.direction}, radial, position});
    data["matter"] = {
        {"status", "hit"}, {"distanceMeters", crossing.distanceMeters}, {"positionMeters", coordinates(position)}};
    if (reading) {
        data["reading"] = describeReading(*reading);
    } else {
        data["matter"]["error"] = reading.error();
    }
}

void addRayQuery(json& data, const LocalTerrainFrame* local, const json& arguments) {
    const auto screen = arguments.find("screen");
    const double horizontal = screen == arguments.end() ? 0.5 : screen->at(0).get<double>();
    const double vertical = screen == arguments.end() ? 0.5 : screen->at(1).get<double>();
    data["screen"] = {horizontal, vertical};
    data["selection"] = {{"status", "unavailable"}};
    data["matter"] = {{"status", "unavailable"}};
    data["collision"] = describeCollision({}, "nativeVoxelFaces");
    data["support"] = describeCollision({}, "verifiedSupport");
    if (!local || !local->snapshot || !local->appearance || (!local->flight && !local->projection)) {
        return;
    }
    if (local->flight && local->flight->revision != engine::planetRun::describeRevision(*local->snapshot)) {
        return;
    }
    const auto ray = local->flight ? engine::camera::cameraRay(*local->flight, horizontal, vertical)
                                   : engine::voxelView::cameraRay(*local->projection, horizontal, vertical);
    if (!ray) {
        data["selection"]["error"] = ray.error();
        return;
    }
    data["ray"] = {{"originMeters", coordinates(ray->originMeters)},
                   {"direction", coordinates(ray->direction)},
                   {"maximumDistanceMeters", ray->maximumDistanceMeters}};
    addMatterIntersection(data, *local->snapshot, *ray);
    // The full perspective ray extends far beyond the local Jolt coordinate limits.
    if (!local->terrain || !local->terrain->collision) {
        return;
    }
    const auto nativeRay = nativeSelectionRay(*local, *ray);
    if (local->flight) {
        data["nativeRayMaximumDistanceMeters"] = nativeRay.maximumDistanceMeters;
    }
    const auto end = world::addVectors(nativeRay.originMeters,
                                       world::scaleVector(nativeRay.direction, nativeRay.maximumDistanceMeters));
    const auto hit = engine::voxelView::pick(nativeRay, local->terrain->collision.get()).matter;
    const auto support =
        local->terrain->collision->castRay(ray->originMeters, end, collision::CollisionSurface::verifiedSupport);
    data["collision"] = describeCollision(hit, "nativeVoxelFaces");
    data["support"] = describeCollision(support, "verifiedSupport");
    data["selection"]["status"] = statusName(hit.status);
    if (hit.contact) {
        data["selection"]["voxelCoordinates"] = describeVoxelIndex(hit.contact->voxel);
        data["voxel"] = describeVoxel(local, hit.contact->voxel);
    }
}
} // namespace

nlohmann::json queryLocalTerrain(const PlanetControl& planet, bool headless, const nlohmann::json& arguments) {
    auto status = planet.read();
    const auto active = planet.localTerrain();
    const auto* submitted = headless ? nullptr : planet.presented();
    // Camera and lighting edits can share the previous terrain geometry while awaiting submission.
    const bool submittedMatches =
        active && submitted && submitted->status.runIdentity == status.runIdentity && submitted->localTerrain == active;
    const auto* local = headless || submittedMatches ? active.get() : nullptr;
    if (headless && local && local->snapshot) {
        status.snapshot = local->snapshot;
    }
    auto data = submittedMatches ? describePlanetFrame(*submitted, planet.presentedFrameNumber())
                                 : describePlanet(status, planet.view());
    // The submitted inspector measurements describe its retained selection. The query has its own site.
    data.erase("reading");
    data.erase("neighborhoods");
    data.erase("neighborhoodError");
    if (!active) {
        data["localTerrain"] = {{"phase", "inactive"}};
    } else if (headless || (!submittedMatches && active->phase == LocalTerrainPhase::failed)) {
        data["localTerrain"] = describeLocalTerrain(*active);
    } else if (!submittedMatches) {
        data["localTerrain"] = {{"phase", "pending"},
                                {"selectionIdentity", std::to_string(active->selectionIdentity)},
                                {"requestedRevision", std::to_string(active->requestedRevision)}};
    }
    if (const auto coordinate = arguments.find("voxelCoordinates"); coordinate != arguments.end()) {
        data["voxel"] = describeVoxel(local, {coordinate->at(0), coordinate->at(1), coordinate->at(2)});
    } else {
        addRayQuery(data, local, arguments);
    }
    return data;
}
} // namespace derivean::application
