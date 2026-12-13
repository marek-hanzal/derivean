#pragma once
#include "SimulationTestSupport.hpp"
#include "insert-motion/fn/AdvanceInserts.hpp"
#include "planet-probe/fn/PointMotion.hpp"
#include "planet/fn/PlanetState.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"
#include <algorithm>

namespace derivean::simulation::test::pulses {

inline world::MaterialBalance stocks(const world::MaterialInventory& inventory) {
    world::MaterialBalance total{};
    for (const auto& [root, layout] : inventory.layouts) {
        const auto view = world::materialAt(inventory, root);
        for (const auto& portion : view.portions) {
            total.mass += portion.balance.mass;
            total.internalEnergy += portion.balance.internalEnergy;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                total.momentum[axis] += portion.balance.momentum[axis];
            }
        }
        for (const auto& insert : layout.inserts) {
            for (const auto& pulse : insert.outgoing) {
                total.internalEnergy += pulse.kineticEnergy;
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    total.momentum[axis] += pulse.momentum[axis];
                }
            }
        }
    }
    return total;
}

inline void checkSecondExchange(int& failures, const planet::PlanetState& initial) {
    const planet::MaterialAction launch = planet::MaterialTransfer{{2681, 750.}, {2681, 100000.}};
    const planet::MaterialAction move = planet::MaterialTransfer{{2681, 100000.125}, {2681, 100010.}};
    const auto first = planet::advancePlanet(initial, {0., 1.e-5}, nullptr, &launch);
    if (!first) {
        requireSimulationCondition(failures, false, "Seed 42 exchange at 10 microseconds");
        return;
    }
    const auto second = planet::advancePlanet(*first, {0., 1.e-5 + 1.e-8}, nullptr, &move);
    requireSimulationCondition(failures, second && second->materials->flowOrigin.has_value(),
                               "Carry the adjacent pulse after 10 microseconds, then advance 10 nanoseconds");
    if (!second || !second->materials->flowOrigin) {
        return;
    }
    const auto& before = *first->materials->inventory;
    const auto& after = *second->materials->flowOrigin->inventory;
    requireSimulationCondition(failures, stocks(before) == stocks(after),
                               "Instantaneous exchange balances exact parcel and wave energy and all momenta");
    // Nearly equal impedances produce an arbitrarily small reflected train.
    // Previously the 38th reflection led to an indeterminate impedance.
    auto later = after;
    requireSimulationCondition(
        failures, magma::advanceInserts(later, second->materials->magmaOcean, 2.e-5) && stocks(later) == stocks(after),
        "Reflections closer than one representable count keep the full transmitted balance");
    const auto& up = initial.grid->cellDirections[2681];
    const auto site = [&](double depth) {
        return world::probeCube(*initial.grid, up, depth, {}).centerMeters;
    };
    const auto direction = world::normalizeVector(up);
    const auto event = std::ranges::find_if(after.history, [](const auto& record) {
        return record.acousticKineticEnergy > 0;
    });
    requireSimulationCondition(
        failures,
        event != after.history.end() &&
            world::computeDotProduct(world::momentumKilogramMetersPerSecond({0, 0, event->acousticMomentum}),
                                     direction) > 0. &&
            world::computeVectorLength(world::subtractVectors(event->recipientCenterMeters, site(100010.))) < 1.e-9,
        "An inward travelling rarefaction transports outward particle momentum to the selected destination");
    const auto incident = planet::pointMotion(*first->materials, site(100000.09)).value();
    const auto carried = planet::pointMotion(*second->materials, site(100009.965)).value();
    const auto vacant = planet::pointMotion(*second->materials, site(100000.09)).value();
    const auto opposite = planet::pointMotion(*second->materials, site(99999.91)).value();
    // Both samples lie inside the same time slice after 10 ns of travel.
    // The local bulk momentum can change by micrometres per second.
    requireSimulationNear(failures, "Transferred negative pressure", carried.pressureAnomalyPascals,
                          incident.pressureAnomalyPascals, 1., "Pa");
    requireSimulationNear(failures, "Transferred velocity", carried.speedMetersPerSecond, incident.speedMetersPerSecond,
                          .0001, "m/s");
    requireSimulationNear(failures, "Replaced stock has no copied wave", vacant.speedMetersPerSecond, 0., .0001, "m/s");
    requireSimulationNear(failures, "Opposite face retains motion", opposite.speedMetersPerSecond,
                          incident.speedMetersPerSecond, .0001, "m/s");
}
} // namespace derivean::simulation::test::pulses
