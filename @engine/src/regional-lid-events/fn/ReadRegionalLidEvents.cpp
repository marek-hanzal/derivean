#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"

#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/ReadRegionalLidVoxelStep.hpp"

namespace derivean::engine::planetEvent {

std::vector<PlanetEvent> readRegionalLidEvents(const simulation::postImpact::PostImpactPlanetCooling& cooling,
    const surfaceExplorer::RegionalSurfaceRelief& relief, double radiusMeters) {
    if (!cooling.lidDeformation || !relief.lidDeformations) return {};

    const auto& lid = *cooling.lidDeformation;
    std::vector<PlanetEvent> events;
    for (std::size_t index = 0; index < lid.edgeIndices.size(); ++index) {
        const auto& contact = lid.shear.contacts[index];
        const auto& bands = contact.bands;
        if (!bands.front().fractureAgeSeconds && !bands.back().fractureAgeSeconds) continue;

        const auto& site = (*relief.lidDeformations)[index];
        const auto identifierPrefix = "lid-edge-" + std::to_string(lid.edgeIndices[index]);
        const bool attached = contact.loading.sharedSolidDepthMeters > 0.0;
        const double voxelStepMeters = attached ?
            surfaceExplorer::readRegionalLidVoxelStepMeters(relief, site, radiusMeters) : 0.0;
        const auto appendFracture = [&](std::size_t bandIndex, const char* suffix, const char* title) {
            const auto& band = bands[bandIndex];
            if (!band.fractureAgeSeconds) return;
            events.push_back({identifierPrefix + suffix, PlanetEventKind::CrustFracture, title, site.up,
                band.fractureAgeSeconds, lid.fractureDepthMeters[index][bandIndex], band.slipMeters, voxelStepMeters});
        };
        appendFracture(0, "-shallow-fracture", "Shallow crust fracture");
        appendFracture(1, "-deep-fracture", "Deep crust fracture");
        if (attached && bands.front().slipMeters != 0.0) {
            events.push_back({identifierPrefix + "-surface-step", PlanetEventKind::TerrainMovement, "Surface step",
                site.up, std::nullopt, 0.0, bands.front().slipMeters, voxelStepMeters});
        }
    }
    return events;
}

} // namespace derivean::engine::planetEvent
