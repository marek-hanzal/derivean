#include "camera/fn/FlightProjection.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/DescribeVoxel.hpp"
#include "mcp/fn/LocalTerrainTools.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/fn/PlanetSource.hpp"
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

void addMatterIntersection(json& data, const engine::planetRun::Snapshot& snapshot, const engine::voxelView::Ray& ray,
                           const std::expected<world::SurfaceRayReading, std::string>& matter) {
    const auto source = planetSource(snapshot);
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

} // namespace

void describeLocalTerrainRay(json& data, const LocalTerrainFrame* local, const json& arguments) {
    const auto screen = arguments.find("screen");
    const double horizontal = screen == arguments.end() ? 0.5 : screen->at(0).get<double>();
    const double vertical = screen == arguments.end() ? 0.5 : screen->at(1).get<double>();
    data["screen"] = {horizontal, vertical};
    data["selection"] = {{"status", "unavailable"}};
    data["matter"] = {{"status", "unavailable"}};
    data["collision"] = describeCollision({}, "nativeVoxelFaces");
    data["support"] = describeCollision({}, "verifiedSupport");
    if (!local || !local->snapshot ||
        (local->flight ? !hasFlightImage(*local) : !local->appearance || !local->projection)) {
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
    const auto reading = readLocalTerrainRay(*local, *ray);
    addMatterIntersection(data, *local->snapshot, *ray, reading.matter);
    if (local->flight && reading.nativeMaximumDistanceMeters > 0) {
        data["nativeRayMinimumDistanceMeters"] = reading.nativeMinimumDistanceMeters;
        data["nativeRayMaximumDistanceMeters"] = reading.nativeMaximumDistanceMeters;
    }
    const auto& hit = reading.selection;
    data["collision"] = describeCollision(reading.collision, "nativeVoxelFaces");
    data["support"] = describeCollision(reading.support, "verifiedSupport");
    data["selection"]["status"] = statusName(hit.status);
    if (hit.contact) {
        data["selection"]["voxelCoordinates"] = describeVoxelIndex(hit.contact->voxel);
        data["voxel"] = describeVoxel(local, hit.contact->voxel);
    }
}
} // namespace derivean::application
