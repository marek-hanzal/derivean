#include "regional-lid-events/fn/ReadRegionalLidEvents.hpp"

#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "post-impact-planet/schema/PostImpactPlanetCooling.hpp"
#include "regional-lid-deformation/fn/ReadRegionalLidVoxelStep.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <glm/geometric.hpp>

namespace derivean::engine::planetEvent {

std::vector<PlanetEvent> readRegionalLidEvents(const simulation::postImpact::PostImpactPlanetCooling& cooling,
                                               const surfaceExplorer::RegionalSurfaceRelief& relief,
                                               double radiusMeters) {
    std::vector<PlanetEvent> events;
    if (const auto& melt = cooling.meltCooling;
        melt && melt->coverDisplacementsMeters[0] != melt->coverDisplacementsMeters[1]) {
        const auto& edge = simulation::postImpact::postImpactPlanetGrid().edges[melt->edgeIndex];
        const auto edgeStart = edge.voronoiStartDirection;
        const auto edgeEnd = edge.voronoiEndDirection;
        const auto location = glm::normalize(glm::dvec3{edgeStart.coordinateX + edgeEnd.coordinateX,
                                                        edgeStart.coordinateY + edgeEnd.coordinateY,
                                                        edgeStart.coordinateZ + edgeEnd.coordinateZ});
        const auto first = relief.columns[melt->regions[0]].topLayer;
        const auto second = relief.columns[melt->regions[1]].topLayer;
        events.push_back({"melt-edge-" + std::to_string(melt->edgeIndex) + "-cover", PlanetEventKind::TerrainMovement,
                          "Pressure-driven crust displacement", location, std::nullopt, 0.0,
                          melt->coverDisplacementsMeters[1] - melt->coverDisplacementsMeters[0],
                          (second - first) * surfaceExplorer::surfaceVoxelHeightMeters});
    }
    if (!cooling.lidDeformation || relief.lidDeformations.empty()) {
        return events;
    }

    const auto& lid = *cooling.lidDeformation;
    for (std::size_t index = 0; index < lid.contactCount; ++index) {
        const auto& contact = lid.shear.contacts[index];
        const auto& bands = contact.bands;
        if (!bands.front().fractureAgeSeconds && !bands.back().fractureAgeSeconds) {
            continue;
        }

        const auto& site = relief.lidDeformations[index];
        const auto identifierPrefix = "lid-edge-" + std::to_string(lid.edgeIndices[index]);
        const bool attached = contact.loading.sharedSolidDepthMeters > 0.0;
        const double voxelStepMeters =
            attached ? surfaceExplorer::readRegionalLidVoxelStepMeters(relief, site, radiusMeters) : 0.0;
        const auto appendFracture = [&](std::size_t bandIndex, const char* suffix, const char* title) {
            const auto& band = bands[bandIndex];
            if (!band.fractureAgeSeconds) {
                return;
            }
            events.push_back({identifierPrefix + suffix, PlanetEventKind::CrustFracture, title, site.up,
                              band.fractureAgeSeconds, lid.fractureDepthMeters[index][bandIndex], band.slipMeters,
                              voxelStepMeters});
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
