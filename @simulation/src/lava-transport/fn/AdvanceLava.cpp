#include "lava-transport/fn/AdvanceLava.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "lava-drainage/fn/DrainLava.hpp"
#include "lava-foundation/fn/ChannelSupport.hpp"
#include "lava-routing/fn/SpreadLava.hpp"
#include "lava-transport/fn/SupplyLava.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet/schema/PlanetMaterials.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "thermal-history/fn/ThermalAccounting.hpp"

#include <algorithm>
#include <limits>

namespace derivean::simulation::planet {
namespace {

bool record(world::LavaDeposit& deposit, const LavaPulse& pulse, double gapVolumeCubicMeters) {
    const auto add = [](auto& target, auto amount) {
        return amount >= 0 && !__builtin_add_overflow(target, amount, &target);
    };
    if (deposit.markerIndex != pulse.markerIndex || deposit.pulses == std::numeric_limits<std::uint64_t>::max() ||
        !add(deposit.delivered.mass, pulse.delivered.mass) ||
        !add(deposit.delivered.internalEnergy, pulse.delivered.internalEnergy) ||
        !add(deposit.emittedEnergy, pulse.emittedEnergy) || !add(deposit.conductedEnergy, pulse.conductedEnergy) ||
        !add(deposit.floorMass, pulse.floorMass) || !add(deposit.roofMass, pulse.roofMass)) {
        return false;
    }
    ++deposit.pulses;
    deposit.gapVolumeCubicMeters = gapVolumeCubicMeters;
    world::QuantityCount accounted = pulse.floorMass + pulse.roofMass;
    for (std::size_t station = 0; station < world::lavaStations; ++station) {
        if (!add(accounted, pulse.stationMass[station]) ||
            !add(deposit.stationMass[station], pulse.stationMass[station])) {
            return false;
        }
    }
    return accounted == pulse.delivered.mass;
}

} // namespace

bool returnLostSupport(const FaultState& faults, MantleWorkspace& workspace) {
    auto& magma = workspace.magma;
    auto& released = magma.assimilated;
    std::size_t written{};
    for (std::size_t index = 0; index < magma.lava.size(); ++index) {
        const auto& deposit = magma.lava[index];
        if (deposit.markerIndex >= faults.markers.size()) {
            return false;
        }
        // Losing the host's elastic network erases the entire material
        // frame. Its tagged shape mixes back into the unsegregated layer.
        if (!faults.markers[deposit.markerIndex].response.fractured) {
            if (__builtin_add_overflow(released.mass, deposit.delivered.mass, &released.mass) ||
                __builtin_add_overflow(released.internalEnergy, deposit.delivered.internalEnergy,
                                       &released.internalEnergy)) {
                return false;
            }
            continue;
        }
        if (written != index) {
            magma.lava[written] = deposit;
        }
        ++written;
    }
    magma.lava.resize(written);
    return true;
}

bool advanceLava(const PlanetMaterials& materials, SilicateColumnState& columns, ThermalBudget& budget,
                 const world::Terrain& terrain, std::span<const MagmaPath> paths, MantleWorkspace& workspace,
                 MantleFlow* flow) {
    auto& magma = workspace.magma;
    auto& lava = magma.lava;
    const auto& network = *materials.network;
    const auto width = columns.heightMeters.size();
    if (paths.size() != terrain.rifts.size() || columns.energyCounts.size() < width ||
        workspace.faults.strength.size() != width) {
        return false;
    }
    // The paths and the profile array have the same ordering. All flows
    // see one bed. None can extract a neighbour's newly landed mass.
    auto next = lava.begin();
    for (std::size_t index = 0; index < paths.size(); ++index) {
        const auto& path = paths[index];
        if (!path.transfer.delivered.mass) {
            continue;
        }
        const auto& rift = terrain.rifts[index];
        const auto cell = path.cellIndex;
        if (cell >= width || rift.markerIndex != path.markerIndex) {
            return false;
        }
        const auto phase = silicateMeltingInterval(0.);
        if (!phase) {
            return false;
        }
        if (path.hostTemperatureKelvin >= phase->solidusKelvin) {
            // The cold half-space approximation has no solution here.
            // Retain a hot sheet for the existing conduit exchange.
            magma.outlets.push_back({cell, path.markerIndex, path.direction, path.outletHeightMeters,
                                     path.feederWidthMeters, path.transfer.delivered});
            continue;
        }
        while (next != lava.end() && next->markerIndex < path.markerIndex) {
            ++next;
        }
        if (next == lava.end() || next->markerIndex != path.markerIndex) {
            next = lava.insert(next, world::LavaDeposit{.markerIndex = path.markerIndex});
        }
        const ChannelSupport support{network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared,
                                     workspace.faults.strength[cell].tensileStrengthPascals};
        double gap{};
        LavaPulse pulse;
        const auto cooled = supplyLava(path, rift, network, columns.conductivityWattsPerMeterKelvin, pulse);
        if (!cooled || !drainLava(terrain, rift, *next, support, pulse, gap) ||
            !spreadLava(terrain, rift, pulse, *cooled) || !record(*next, pulse, gap)) {
            return false;
        }
        ++next;
        auto& energy = columns.energyCounts[columns.energyCounts.size() - width + cell];
        if (pulse.emittedEnergy >= energy || !addThermalCounts(budget.emitted, pulse.emittedEnergy)) {
            return false;
        }
        energy -= pulse.emittedEnergy;
        if (flow) {
            flow->lavaPulses.push_back(pulse);
        }
    }
    return true;
}

} // namespace derivean::simulation::planet
