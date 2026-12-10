#pragma once

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyTranslatedCrustColumn(const simulation::postImpact::PostImpactPlanetCooling& cooling) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    using namespace simulation::postImpact;
    if (!cooling.lidDeformation || !cooling.lidTransport) {
        return false;
    }
    const auto& grid = postImpactPlanetGrid();
    const auto& changes = cooling.lidTransport->substrateVolumeChangeCubicMetersPerSquareMeter;
    auto freeCooling = cooling;
    freeCooling.lidTransport.reset();
    const auto unshifted = buildRegionalSurfaceRelief(freeCooling, surfaceRadiusMeters);
    const auto shifted = buildRegionalSurfaceRelief(cooling, surfaceRadiusMeters);
    const auto map = buildPlanetSurfaceMap(cooling, shifted);
    bool volumeAndLayersMatch = true;
    for (std::size_t region = 0; region < changes.size(); ++region) {
        const auto& before = unshifted.columns[region];
        const auto& after = shifted.columns[region];
        const auto difference = after.topLayer - before.topLayer;
        if (changes[region] == 0.0) {
            volumeAndLayersMatch =
                volumeAndLayersMatch && difference == 0 && before.solidBaseLayer == after.solidBaseLayer;
            continue;
        }
        const bool sameSolidLayers = before.solidBaseLayer && after.solidBaseLayer &&
                                     *after.solidBaseLayer - *before.solidBaseLayer == difference &&
                                     *after.solidBaseLayer < after.topLayer;
        volumeAndLayersMatch = volumeAndLayersMatch && sameSolidLayers &&
                               before.volumeChangeCubicMetersPerSquareMeter + changes[region] ==
                                   after.volumeChangeCubicMetersPerSquareMeter &&
                               map.elevation.values[region] == surfaceVoxelColumnElevationMeters(after);
    }

    const auto center = cooling.lidDeformation->sharedRegionIndex;
    const auto& direction = grid.cellDirections[center];
    const auto explorer = placeSurfaceExplorer({direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    SurfaceRelief relief{};
    relief.regions = shifted;
    const double height = surfaceVoxelColumnElevationMeters(shifted.columns[center]);
    const double displacement = height - surfaceVoxelColumnElevationMeters(unshifted.columns[center]);
    const double ground = readSurfaceExplorerGroundElevationMeters(explorer, surfaceRadiusMeters, &relief);
    const std::array<glm::vec4, 1> chunks{{{0.0f, 0.0f, 2.0f, 0.0f}}};
    PlanetSurfaceUniforms uniforms{};
    RegionalSurfaceGeometry geometry;
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, explorer, surfaceRadiusMeters, &relief);
    const bool matchingRoof = geometry.chunkCount == 1 && geometry.wallCount == 0 && geometry.drawWords[1].x == height;

    const SurfacePlayerCollision collision; // Owns Jolt initialization for the production tile builder.
    const auto shape = buildSurfaceCollisionTile(explorer, &relief, surfaceRadiusMeters, {0, 0});
    constexpr float horizontalCellCenterMeters = 0.5f / surfaceCellsPerMeter;
    const JPH::Vec3 origin{horizontalCellCenterMeters, static_cast<float>(height + 0.5), horizontalCellCenterMeters};
    JPH::RayCastResult hit;
    const bool matchingCollider =
        shape->CastRay({origin - shape->GetCenterOfMass(), {0.0f, -1.0f, 0.0f}}, {}, hit) && hit.mFraction == 0.5f;
    std::printf("[regional-crust-column] center moved %+.4f m, solid layers=%d ground=%d map/mesh=%d collider=%d\n",
                displacement, volumeAndLayersMatch, ground == height, matchingRoof, matchingCollider);
    return displacement >= surfaceVoxelHeightMeters && volumeAndLayersMatch && ground == height && matchingRoof &&
           matchingCollider;
}

} // namespace derivean::application::test
