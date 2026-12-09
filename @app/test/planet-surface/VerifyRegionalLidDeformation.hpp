#pragma once

#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-relief/fn/BuildRegionalSurfaceRelief.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyRegionalLidDeformation(const simulation::postImpact::PostImpactPlanetCooling& cooling) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    constexpr double radiusMeters = simulation::postImpact::surfaceRadiusMeters;
    if (!cooling.lidDeformation || !cooling.lidDeformation->contact.bands.front().fractureAgeSeconds) return false;
    const auto regionalRelief = buildRegionalSurfaceRelief(cooling, radiusMeters);
    if (!regionalRelief.lidDeformation) return false;
    const auto& site = *regionalRelief.lidDeformation;
    SurfaceRelief relief{site.east, site.up, site.south, 0, {}, {}};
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
        sampleRegionalLidVolumeCorrection(site, site.firstRegion, site.up + 0.01 * site.east, radiusMeters) != 0.0) return false;

    const std::array<glm::vec4, 2> chunks{{{-2.0f, 0.0f, 2.0f, 0.0f}, {0.0f, 0.0f, 2.0f, 0.0f}}};
    PlanetSurfaceUniforms uniforms{};
    RegionalSurfaceGeometry geometry;
    buildRegionalSurfaceGeometry(geometry, uniforms, chunks, explorer, radiusMeters, &relief);
    bool sawSharedRiser = false;
    for (std::size_t word = uniforms.regionalGeometry.x; word < geometry.drawWords.size(); word += surfaceWallDrawWords) {
        const auto edge = geometry.drawWords[word];
        if (edge.x != 0.0f || edge.z != 0.0f || std::min(edge.y, edge.w) != 0.0f ||
            std::max(edge.y, edge.w) != 2.0f * samplingDistance) continue;
        const auto heights = geometry.drawWords[word + 2U];
        sawSharedRiser = heights.x == std::min(firstGround, secondGround) && heights.y == std::max(firstGround, secondGround);
        break;
    }

    auto lockedCooling = cooling;
    lockedCooling.lidDeformation->contact = {};
    relief.regions = buildRegionalSurfaceRelief(lockedCooling, radiusMeters);
    const double lockedOffset = groundAt(samplingDistance) - groundAt(-samplingDistance);
    const double actualOffset = secondGround - firstGround;
    const bool visible = std::abs(actualOffset - lockedOffset) >= surfaceVoxelHeightMeters;
    std::printf("[regional-lid-slip] occupied relief: %+.4f m locked, %+.4f m slipped, matching wall/support=%d\n",
        lockedOffset, actualOffset, sawSharedRiser);
    return visible && sawSharedRiser;
}

} // namespace derivean::application::test
