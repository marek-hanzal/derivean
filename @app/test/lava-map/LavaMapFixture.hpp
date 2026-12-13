#pragma once

#include "MantleMapFixture.hpp"
#include "SupportMapFixture.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"

namespace derivean::application::test {

constexpr world::QuantityCount oneKilogram = world::QuantityCount{1} << world::massFractionBits;
constexpr world::QuantityCount oneJoule = world::QuantityCount{1} << world::internalEnergyFractionBits;

// Markers 6 and 7 share cell 155, across the antimeridian from the peak in 144.
// Their current positions differ from both their initial cells and each other.
inline render::world::PlanetSurfaceMap lavaMapFixture() {
    using namespace simulation::planet;
    const auto planet = mantleMapFixture(smallMapFixture().value(), 1);
    auto map = buildPlanetSessionMap(planet, 12, 2, 1, 750.).value();
    auto flow = std::make_shared<MantleFlow>(*map.mantleFlow);
    auto faults = std::make_shared<FaultState>();
    faults->markers.resize(map.grid->totalCellCount);
    faults->markers[6].direction = simulation::sphere::computeDirectionFromGeographicDegrees(2.5, 177.5);
    faults->markers[7].direction = simulation::sphere::computeDirectionFromGeographicDegrees(6.5, 173.5);
    faults->markers[8].direction = simulation::sphere::computeDirectionFromGeographicDegrees(-2.5, -173.5);
    flow->faults = faults;
    LavaPulse pulse{.markerIndex = 7,
                    .cellIndex = 155,
                    .delivered = {9 * oneKilogram + 1, 120 * oneJoule},
                    .durationSeconds = .125,
                    .outletHeightMeters = -7.25,
                    .emittedEnergy = 13 * oneJoule,
                    .conductedEnergy = 17 * oneJoule,
                    .floorMass = 2 * oneKilogram,
                    .roofMass = oneKilogram};
    pulse.stationMass[11] = 6 * oneKilogram + 1;
    auto smaller = pulse;
    smaller.markerIndex = 6;
    --smaller.delivered.mass;
    --smaller.stationMass[11];
    flow->lavaPulses = {smaller, pulse};
    map.mantleFlow = flow;
    auto inventory = std::make_shared<world::MaterialInventory>(*map.inventory);
    for (const auto& addition : flow->lavaPulses) {
        world::LavaDeposit deposit{.markerIndex = addition.markerIndex,
                                   .pulses = 2,
                                   .delivered = {16 * oneKilogram, 240 * oneJoule},
                                   .emittedEnergy = addition.emittedEnergy,
                                   .conductedEnergy = addition.conductedEnergy,
                                   .floorMass = addition.floorMass,
                                   .roofMass = addition.roofMass,
                                   .gapVolumeCubicMeters = .25,
                                   .stationMass = addition.stationMass};
        deposit.stationMass[0] = deposit.delivered.mass - addition.delivered.mass;
        inventory->magma.lava.push_back(deposit);
    }
    world::LavaDeposit peak{.markerIndex = 8, .pulses = 17, .delivered = {.mass = 256 * oneKilogram}};
    peak.stationMass[0] = peak.delivered.mass;
    inventory->magma.lava.push_back(peak);
    map.inventory = inventory;
    return map;
}

} // namespace derivean::application::test
