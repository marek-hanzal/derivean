#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/ReadRegionalLidVoxelStep.hpp"

namespace derivean::engine::planetEvent {

std::vector<PlanetEvent> readRegionalLidEvents(const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters) {
    if (!cooling.lidDeformation || !relief.lidDeformation) return {};

    const auto& lid = *cooling.lidDeformation;
    const auto& bands = lid.contact.bands;
    if (!bands.front().fractureAgeSeconds && !bands.back().fractureAgeSeconds) return {};

    const auto direction = relief.lidDeformation->up;
    const auto identifierPrefix = "lid-edge-" + std::to_string(lid.edgeIndex);
    const double voxelStepMeters = lid.sharedSolidDepthMeters > 0.0 ?
        surfaceExplorer::readRegionalLidVoxelStepMeters(relief, radiusMeters) : 0.0;
    std::vector<PlanetEvent> events;
    const auto appendFracture = [&](std::size_t bandIndex, const char* suffix, const char* title) {
        const auto& band = bands[bandIndex];
        if (!band.fractureAgeSeconds) return;
        events.push_back({identifierPrefix + suffix, PlanetEventKind::CrustFracture, title, direction,
            band.fractureAgeSeconds, lid.fractureDepthMeters[bandIndex], band.slipMeters, voxelStepMeters});
    };
    appendFracture(0, "-shallow-fracture", "Shallow crust fracture");
    appendFracture(1, "-deep-fracture", "Deep crust fracture");
    if (lid.sharedSolidDepthMeters > 0.0 && bands.front().slipMeters != 0.0) {
        events.push_back({identifierPrefix + "-surface-step", PlanetEventKind::TerrainMovement, "Surface step",
            direction, std::nullopt, 0.0, bands.front().slipMeters, voxelStepMeters});
    }
    return events;
}

} // namespace derivean::engine::planetEvent
