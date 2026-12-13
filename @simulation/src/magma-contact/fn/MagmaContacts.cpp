#include "magma-contact/fn/MagmaContacts.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/Terrain.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

double exposedWidthMeters(const world::TerrainRift& rift, const world::TerrainColumn& column, double radiusMeters) {
    // A ray has at most one gap. Only inside the mouth is the floor the
    // exposed upper cut, with rock below it and exterior all the way out.
    // At altitude a narrow gap can round away in the absolute column
    // endpoints. The positive thickness of its solid roof still seals it.
    if (rift.lava.roofMeters > 0. || rift.halfMouthMeters == 0. || column.faultMarkerIndex != rift.markerIndex ||
        world::hasTerrainGap(column)) {
        return 0.;
    }
    // Require the whole projection uncertainty to fit the untapered
    // section. At a wall even a gap-free ray could be on the solid lip.
    // The sample is the frame axis itself. Account for residual nonorthogonality
    // of this stored frame even at the centre of an almost closed mouth.
    const auto& [normal, strike, direction] = rift.frame.axes;
    const double uncertaintyMeters = radiusMeters * world::projectionRoundoff;
    const double acrossMeters = radiusMeters * std::abs(world::computeDotProduct(direction, normal));
    const double alongMeters = radiusMeters * std::abs(std::atan2(world::computeDotProduct(direction, strike),
                                                                  world::computeVectorLengthSquared(direction)));
    if (acrossMeters + uncertaintyMeters >= rift.halfMouthMeters ||
        alongMeters + uncertaintyMeters >= rift.halfLengthMeters - rift.tipLengthMeters) {
        return 0.;
    }
    return 2. * rift.halfMouthMeters;
}

} // namespace

bool collectMagmaContacts(const world::WorldGrid& grid, std::span<const double> heightsMeters,
                          std::span<const double> basalDisplacementsMeters, const FaultState& faults,
                          std::vector<MagmaContact>& contacts, const LavaFoundation& foundation,
                          std::shared_ptr<const world::Terrain>* bed) {
    if (bed) {
        bed->reset();
    }
    // Before the first fracture no route needs the continuous bed.
    const auto fractured = [](const FaultMarker& marker) {
        return marker.response.fractured;
    };
    if (faults.markers.empty() ||
        (faults.markers.size() == grid.totalCellCount && std::ranges::none_of(faults.markers, fractured))) {
        contacts.clear();
        return true;
    }
    const auto geometry = reconstructTerrain(grid, heightsMeters, basalDisplacementsMeters, faults, foundation);
    if (!geometry) {
        return false;
    }
    contacts.clear();
    if (!*geometry) {
        return true;
    }
    if (bed) {
        *bed = *geometry;
    }
    const auto& terrain = **geometry;
    const auto& radii = grid.sphericalRadiiMeters;
    const double basalHeightMeters = radii[radii.size() - 3] - grid.planetRadiusMeters;
    // Indexing shrinks competing profiles in place. The per-cell index
    // can reference a profile more than once across its spatial extent.
    contacts.reserve(terrain.rifts.size());
    for (const auto& rift : terrain.rifts) {
        const auto direction = rift.frame.axes[2];
        const auto cell = world::locateSurfaceCell(grid, direction);
        const auto column = world::terrainColumn(terrain, direction);
        const double source = basalHeightMeters + basalDisplacementsMeters[cell];
        contacts.push_back(
            {.markerIndex = rift.markerIndex,
             .cellIndex = cell,
             .direction = direction,
             .sourceHeightMeters = source,
             .outletHeightMeters = world::hasTerrainGap(column) ? column.floorHeightMeters : column.surfaceHeightMeters,
             .mouthWidthMeters = exposedWidthMeters(rift, column, grid.planetRadiusMeters),
             .halfLengthMeters = rift.halfLengthMeters,
             .tipLengthMeters = rift.tipLengthMeters,
             .hostThicknessMeters = world::equivalentHeightMeters(grid.planetRadiusMeters, heightsMeters[cell]) -
                                    world::equivalentHeightMeters(grid.planetRadiusMeters, source)});
    }
    return true;
}

} // namespace derivean::simulation::planet
