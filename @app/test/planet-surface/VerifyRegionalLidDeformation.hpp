#pragma once

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyRegionalLidDeformation(const simulation::postImpact::PostImpactPlanetCooling& cooling,
                                                       std::size_t contactIndex) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;
    if (!cooling.lidDeformation ||
        !cooling.lidDeformation->shear.contacts[contactIndex].bands.front().fractureAgeSeconds) {
        return false;
    }
    const auto regionalRelief = buildRegionalSurfaceRelief(cooling, radiusMeters);
    if (contactIndex >= regionalRelief.lidDeformations.size()) {
        return false;
    }
    const auto& site = regionalRelief.lidDeformations[contactIndex];
    SurfaceRelief relief{};
    relief.regions = regionalRelief;
    SurfaceExplorer explorer{site.east, site.up, site.south};
    constexpr double samplingDistance = 0.5 / surfaceCellsPerMeter;
    const auto groundAt = [&](double across) {
        explorer.chartMeters = {across, samplingDistance};
        return readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
    };
    const double firstGround = groundAt(-samplingDistance);
    const double secondGround = groundAt(samplingDistance);
    const auto first = site.up - samplingDistance / radiusMeters * site.east;
    const auto second = site.up + samplingDistance / radiusMeters * site.east;
    const double firstCorrection = sampleRegionalLidVolumeCorrection(site, site.firstRegion, first, radiusMeters);
    const double secondCorrection = sampleRegionalLidVolumeCorrection(site, site.secondRegion, second, radiusMeters);
    if (std::abs(firstCorrection + secondCorrection) > 1e-12 ||
        sampleRegionalLidVolumeCorrection(site, site.firstRegion, site.up + 0.01 * site.east, radiusMeters) != 0.0) {
        return false;
    }

    const std::array<glm::vec4, 2> chunks{{{-2.0f, 0.0f, 2.0f, 0.0f}, {0.0f, 0.0f, 2.0f, 0.0f}}};
    PlanetSurfaceUniforms uniforms{};
    RegionalSurfaceGeometry geometry;
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, explorer, radiusMeters, &relief);
    bool sawSharedRiser = false;
    for (std::size_t word = uniforms.regionalGeometry.x; word < geometry.drawWords.size();
         word += surfaceWallDrawWords) {
        const auto edge = geometry.drawWords[word];
        if (edge.x != 0.0f || edge.z != 0.0f || std::min(edge.y, edge.w) != 0.0f ||
            std::max(edge.y, edge.w) != 2.0f * samplingDistance) {
            continue;
        }
        const auto heights = geometry.drawWords[word + 2U];
        sawSharedRiser =
            heights.x == std::min(firstGround, secondGround) && heights.y == std::max(firstGround, secondGround);
        break;
    }

    const bool highSecond = secondGround > firstGround;
    const auto minimumCell = glm::ivec2{highSecond ? 0 : -static_cast<int>(cellsPerSurfaceChunkSide), 0};
    const SurfacePlayerCollision collision; // Owns Jolt initialization for the production tile builder.
    const auto shape = buildSurfaceCollisionTile(explorer, &relief, radiusMeters, minimumCell);
    const auto castFromLowerBank = [&](double elevation, JPH::RayCastResult& hit) {
        const float localEdge = highSecond ? 0.0f : static_cast<float>(smallestSurfaceChunkMeters);
        const float towardWall = highSecond ? 1.0f : -1.0f;
        const JPH::Vec3 origin{localEdge - towardWall * static_cast<float>(samplingDistance),
                               static_cast<float>(elevation), static_cast<float>(samplingDistance)};
        const JPH::Vec3 direction{towardWall * static_cast<float>(2.0 * samplingDistance), 0.0f, 0.0f};
        return shape->CastRay({origin - shape->GetCenterOfMass(), direction}, {}, hit);
    };
    const double upperGround = std::max(firstGround, secondGround);
    const double lowerGround = std::min(firstGround, secondGround);
    JPH::RayCastResult lowerHit, upperHit, aboveHit;
    const bool matchingCollider =
        castFromLowerBank(lowerGround + 0.5 * surfaceVoxelHeightMeters, lowerHit) && lowerHit.mFraction == 0.5f &&
        castFromLowerBank(upperGround - 0.5 * surfaceVoxelHeightMeters, upperHit) && upperHit.mFraction == 0.5f &&
        !castFromLowerBank(upperGround + 0.5 * surfaceVoxelHeightMeters, aboveHit);

    const double measuredStep = secondGround - firstGround;
    const auto& firstColumn = regionalRelief.columns[site.firstRegion];
    const auto& secondColumn = regionalRelief.columns[site.secondRegion];
    const bool usesMovedColumns = firstGround == surfaceVoxelColumnElevationMeters(firstColumn) &&
                                  secondGround == surfaceVoxelColumnElevationMeters(secondColumn);
    std::printf("[regional-lid-slip] contact %zu: step %+.4f m, projected columns=%d mesh=%d collider=%d\n",
                contactIndex, measuredStep, usesMovedColumns, sawSharedRiser, matchingCollider);
    return usesMovedColumns && sawSharedRiser && matchingCollider;
}

} // namespace derivean::application::test
