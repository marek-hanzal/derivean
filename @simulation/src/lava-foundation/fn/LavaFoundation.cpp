#include "lava-foundation/fn/LavaFoundation.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "lava-foundation/fn/ChannelSupport.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaChannel.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain/schema/Terrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

double volume(world::QuantityCount mass, double density) {
    return world::massKilograms({.mass = mass}) / density;
}

// Reconcile once with the advected, intersected section. When two banks
// meet, the displaced plug joins the central surface stock. Reopening does
// not resurrect a roof that has already fallen.
bool fitChannel(world::TerrainRift* rift, world::LavaDeposit& deposit, double density, const ChannelSupport* support) {
    if (!rift) {
        deposit.stationMass.front() += deposit.floorMass + deposit.roofMass;
        deposit.floorMass = 0;
        deposit.roofMass = 0;
        deposit.gapVolumeCubicMeters = 0.;
        return true;
    }
    const double area = world::lavaChannelAreaSquareMeters(*rift);
    const double limit = area > 0. ? world::lavaChannelCapacityMeters(*rift) : 0.;
    world::QuantityCount capacity{};
    if (limit > 0. && !world::quantizeMass(density * world::lavaChannelVolumeCubicMeters(*rift, limit), capacity)) {
        return false;
    }
    auto& floor = deposit.floorMass;
    auto& roof = deposit.roofMass;
    if (roof) {
        const double depth =
            capacity > 0 ? world::lavaChannelFillMeters(*rift, volume(std::min(floor, capacity), density)) : 0.;
        const double thickness = area > 0. ? volume(roof, density) / area : 0.;
        const double space = (limit - depth - thickness) * area;
        if (space > 0. && depth >= rift->overlapMeters && (!support || supportsLavaRoof(*rift, thickness, *support))) {
            if (space < deposit.gapVolumeCubicMeters) {
                deposit.gapVolumeCubicMeters = space;
            }
            // The product and division by area, followed by two height
            // sums, can put a full channel one spacing above its low lip.
            // Direct the projection error into air, never either rock stock.
            double gap = deposit.gapVolumeCubicMeters / area;
            if (depth + gap + thickness > limit) {
                gap = std::min(gap, std::max(0., std::nextafter(limit - thickness, 0.) - depth));
            }
            rift->lava = {depth, gap, thickness};
            return true;
        }
        floor += roof;
        roof = 0;
        deposit.gapVolumeCubicMeters = 0.;
    }
    if (floor > capacity) {
        deposit.stationMass.front() += floor - capacity;
        floor = capacity;
    }
    if (floor) {
        const double height = world::lavaChannelFillMeters(*rift, volume(floor, density));
        if (!(height >= 0. && std::isfinite(height))) {
            return false;
        }
        rift->lava.fillMeters = std::min(height, limit);
    }
    return true;
}

bool shape(world::Terrain& terrain, const FaultState& faults, const world::LavaDeposit& deposit, double density) {
    if (deposit.markerIndex >= faults.markers.size()) {
        return false;
    }
    const auto& marker = faults.markers[deposit.markerIndex];
    if (!marker.response.fractured) {
        return false;
    }
    const auto strike = world::computeCrossProduct(marker.direction, marker.normal);
    const world::MaterialFrame frame{world::scaleVector(marker.direction, terrain.radiusMeters),
                                     {marker.normal, strike, marker.direction}};
    auto& lobes = terrain.lava.lobes;
    for (std::size_t station = 0; station < world::lavaStations; ++station) {
        if (const auto mass = deposit.stationMass[station]) {
            lobes.push_back(world::lavaLobe(frame, station, volume(mass, density)));
        }
    }
    return true;
}

} // namespace

bool projectLava(world::Terrain& terrain, const world::WorldGrid& grid, const FaultState& faults,
                 const LavaFoundation& foundation) {
    const auto deposits = foundation.deposits;
    if (deposits.empty()) {
        return true;
    }
    const auto density = foundation.densityKilogramsPerCubicMeter;
    if (!(density > 0. && std::isfinite(density)) ||
        (!foundation.moving.empty() &&
         (deposits.data() != foundation.moving.data() || deposits.size() != foundation.moving.size()))) {
        return false;
    }
    auto rift = terrain.rifts.begin();
    for (std::size_t index = 0; index < deposits.size(); ++index) {
        const auto& deposit = deposits[index];
        while (rift != terrain.rifts.end() && rift->markerIndex < deposit.markerIndex) {
            ++rift;
        }
        auto* profile = rift != terrain.rifts.end() && rift->markerIndex == deposit.markerIndex ? &*rift : nullptr;
        if (foundation.moving.empty()) {
            auto checked = deposit;
            if (!fitChannel(profile, checked, density, nullptr) || checked != deposit) {
                return false;
            }
        } else {
            if (deposit.markerIndex >= faults.markers.size()) {
                return false;
            }
            const auto cell = world::locateSurfaceCell(grid, faults.markers[deposit.markerIndex].direction);
            if (cell >= foundation.strength.size()) {
                return false;
            }
            const ChannelSupport support{density * foundation.gravityMetersPerSecondSquared,
                                         foundation.strength[cell].tensileStrengthPascals};
            if (!fitChannel(profile, foundation.moving[index], density, &support)) {
                return false;
            }
        }
        if (!shape(terrain, faults, deposit, density)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
