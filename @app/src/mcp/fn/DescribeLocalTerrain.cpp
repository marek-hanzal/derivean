#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "camera/schema/FlightView.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/LocalTerrainTools.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "voxel-view/schema/Projection.hpp"

namespace derivean::application {
namespace {
using nlohmann::json;

const char* phaseName(LocalTerrainPhase phase) {
    switch (phase) {
    case LocalTerrainPhase::pending:
        return "pending";
    case LocalTerrainPhase::ready:
        return "ready";
    case LocalTerrainPhase::stale:
        return "stale";
    case LocalTerrainPhase::failed:
        return "failed";
    }
    throw std::logic_error("Unknown local terrain phase");
}

json describeProjection(const engine::voxelView::Projection& projection) {
    return {{"originMeters", coordinates(projection.originMeters)},
            {"centerRelativeMeters", coordinates(projection.centerRelativeMeters)},
            {"towardCamera", coordinates(projection.towardCamera)},
            {"right", coordinates(projection.right)},
            {"up", coordinates(projection.up)},
            {"widthMeters", projection.widthMeters},
            {"heightMeters", projection.heightMeters},
            {"depthMeters", projection.depthMeters},
            {"metersPerPixel", projection.metersPerPixel},
            {"widthPixels", projection.widthPixels},
            {"heightPixels", projection.heightPixels}};
}

json describeFlight(const engine::camera::FlightView& flight) {
    const auto& viewport = flight.viewport;
    return {{"projection", "perspective"},
            {"eyeMeters", coordinates(flight.eyeMeters)},
            {"originMeters", coordinates(flight.originMeters)},
            {"forward", coordinates(flight.forward)},
            {"right", coordinates(flight.right)},
            {"up", coordinates(flight.up)},
            {"outward", coordinates(flight.outward)},
            {"speedMetersPerSecond", flight.speedMetersPerSecond},
            {"pitchRadians", flight.pitchRadians},
            {"nearMeters", flight.nearMeters},
            {"farMeters", flight.farMeters},
            {"tangentHalfVertical", flight.tangentHalfVertical},
            {"viewport",
             {{"x", viewport.leftPixels},
              {"y", viewport.topPixels},
              {"width", viewport.widthPixels},
              {"height", viewport.heightPixels}}}};
}

json describeRegions(const engine::voxelStream::Frame& terrain) {
    const auto& metrics = terrain.metrics;
    return {{"selection", std::to_string(terrain.selection)},
            {"regionCount", terrain.regions.size()},
            {"readyRegionCount", metrics.readyRegionCount},
            {"reusedRegionCount", metrics.reusedRegionCount},
            {"surfaceFaceCount", metrics.surfaceFaceCount},
            {"geometryMilliseconds", metrics.geometryMilliseconds},
            {"collisionMilliseconds", metrics.collisionMilliseconds},
            {"firstReadyMilliseconds", metrics.firstReadyMilliseconds},
            {"completeMilliseconds", metrics.completeMilliseconds}};
}
} // namespace

bool hasFlightImage(const LocalTerrainFrame& local) {
    // Exterior coverage can be complete beyond the reach of all native voxel and collision products.
    if (!local.flight || !local.flightTerrain || !local.snapshot || local.projection) {
        return false;
    }
    const auto& revision = local.flight->revision;
    return revision == engine::planetRun::describeRevision(*local.snapshot) &&
           revision == local.flightTerrain->revision && local.flightTerrain->native == local.appearance &&
           static_cast<bool>(local.terrain) == static_cast<bool>(local.appearance) &&
           (!local.terrain || revision == local.terrain->source.revision);
}

nlohmann::json describeLocalTerrain(const LocalTerrainFrame& local) {
    json data{{"phase", phaseName(local.phase)},
              {"requestedRevision", std::to_string(local.requestedRevision)},
              {"selectionIdentity", std::to_string(local.selectionIdentity)},
              {"focusMeters", coordinates(local.focusMeters)},
              {"spanMeters", local.spanMeters},
              {"daylight", local.daylight},
              {"towardLight", coordinates(local.lighting.towardLight)},
              {"irradianceWattsPerSquareMeter", local.lighting.irradianceWattsPerSquareMeter},
              {"halfResponseWattsPerSquareMeterSteradian", local.lighting.halfResponseWattsPerSquareMeterSteradian},
              {"voxelEdgeMeters", engine::voxelGrid::VoxelEdgeMeters}};
    if (local.daylight && local.lighting.distanceMeters > 0) {
        data["starDistanceMeters"] = local.lighting.distanceMeters;
        data["directLightOccluded"] = local.lighting.occluded;
    }
    if (local.snapshot) {
        const auto boundary = engine::planetRun::describeRevision(*local.snapshot);
        data["runIdentity"] = std::to_string(boundary.runIdentity);
        data["revision"] = std::to_string(boundary.revision);
    }
    if (local.flight) {
        data.erase("spanMeters");
        data.erase("focusMeters");
        if (hasFlightImage(local) || (!local.flightTerrain && local.snapshot &&
                                      local.flight->revision == engine::planetRun::describeRevision(*local.snapshot))) {
            data["camera"] = describeFlight(*local.flight);
        }
    } else if (local.projection) {
        data["camera"] = describeProjection(*local.projection);
    }
    if (local.terrain) {
        data["regions"] = describeRegions(*local.terrain);
    }
    if (local.appearance || local.flightTerrain) {
        data["appearanceMilliseconds"] = local.appearanceMilliseconds;
    }
    if (local.selection) {
        data["selection"] = describeVoxelContact(*local.selection);
    }
    if (local.reading) {
        data["reading"] = describeReading(*local.reading);
    }
    if (!local.error.empty()) {
        data["error"] = local.error;
    }
    return data;
}

nlohmann::json describeVoxelContact(const engine::voxelCollision::CollisionContact& contact) {
    return {{"voxelCoordinates", describeVoxelIndex(contact.voxel)},
            {"face", voxelFaceName(contact.face)},
            {"positionMeters", coordinates(contact.positionMeters)},
            {"distanceMeters", contact.distanceMeters},
            {"hasVerifiedSupport", contact.hasVerifiedSupport}};
}

nlohmann::json describeVoxelIndex(engine::voxelGrid::VoxelIndex index) {
    return {std::to_string(index.coordinateX), std::to_string(index.coordinateY), std::to_string(index.coordinateZ)};
}

const char* voxelFaceName(engine::voxelGrid::VoxelFace face) {
    using engine::voxelGrid::VoxelFace;
    switch (face) {
    case VoxelFace::negativeX:
        return "negativeX";
    case VoxelFace::positiveX:
        return "positiveX";
    case VoxelFace::negativeY:
        return "negativeY";
    case VoxelFace::positiveY:
        return "positiveY";
    case VoxelFace::negativeZ:
        return "negativeZ";
    case VoxelFace::positiveZ:
        return "positiveZ";
    }
    throw std::logic_error("Unknown native voxel face");
}
} // namespace derivean::application
