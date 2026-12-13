#pragma once

#include "fault-history/schema/FaultState.hpp"
#include "lava-foundation/fn/ChannelSupport.hpp"
#include "mantle-transport/schema/MantleNetwork.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "silicate-thermal/fn/SilicateThermalState.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"
#include "thermal-history/fn/ThermalInterval.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-magma/schema/MagmaInventory.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/Terrain.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::simulation::planet {

// One delivery at most per contact and physical interval. The first
// fracture may be inside the first supplying interval, never at its end.
// Calendar spacing stays constant after generation.
[[nodiscard]] inline bool enoughLavaIntervals(const std::vector<time::SimulationClock>& boundaries,
                                              time::SimulationClock start, time::SimulationClock failure,
                                              std::uint64_t pulses) {
    const auto first =
        std::upper_bound(boundaries.begin(), boundaries.end(), failure, [](const auto& left, const auto& right) {
            return time::compareSimulationClocks(left, right) < 0;
        });
    const auto completed = static_cast<std::uint64_t>(boundaries.end() - first);
    if (pulses <= completed) {
        return true;
    }
    const auto end = chronology::planetGenerationEnd;
    const auto since = time::compareSimulationClocks(failure, end) > 0 ? failure : end;
    const auto elapsed = time::computeSimulationClockDifferenceSeconds(start, since);
    return elapsed > static_cast<double>(pulses - completed - 1) * thermalIntervalSeconds(end);
}

// After validating nonnegative shares and exact sums in validMagma,
// check the residual enthalpy retained at emplacement, before host mixing.
[[nodiscard]] inline bool validLavaResidual(const world::LavaDeposit& deposit, double onsetJoulesPerKilogram) {
    const auto remaining = deposit.delivered.internalEnergy - deposit.emittedEnergy - deposit.conductedEnergy;
    const auto expected = world::massKilograms({.mass = deposit.delivered.mass}) * onsetJoulesPerKilogram;
    if (deposit.pulses == 1) {
        world::QuantityCount exact{};
        return world::quantizeHeat(expected, exact) && exact == remaining;
    }
    // Each positive term has one mass projection and one multiplication.
    // The total has the same two operations plus projection of the retained
    // energy. Allow four binary64 epsilons and half a heat count per pulse.
    const double observed = world::internalEnergyJoules({.internalEnergy = remaining});
    const double rounding = std::ldexp(static_cast<double>(deposit.pulses), -world::internalEnergyFractionBits - 1);
    return std::abs(observed - expected) <= rounding + 4. * std::numeric_limits<double>::epsilon() * expected;
}

[[nodiscard]] inline bool validLavaHistory(const world::MagmaInventory& magma, const FaultState& faults,
                                           time::SimulationClock start, double densityKilogramsPerCubicMeter) {
    if (magma.lava.empty()) {
        return true;
    }
    const auto phase = silicateMeltingInterval(0.);
    if (!phase || !(densityKilogramsPerCubicMeter > 0.)) {
        return false;
    }
    const double onset = silicateHeatCapacityJoulesPerKilogramKelvin * phase->solidusKelvin;
    std::vector<time::SimulationClock> boundaries;
    for (time::SimulationClock boundary{};
         time::compareSimulationClocks(boundary, start) < 0 &&
         time::compareSimulationClocks(boundary, chronology::planetGenerationEnd) < 0;) {
        boundary = nextThermalAnchor(boundary);
        boundaries.push_back(boundary);
    }
    for (const auto& deposit : magma.lava) {
        // Drained liquid is a subset of the outer and central stations.
        // Losing support can add to those stations and only shrink a gap.
        const auto spread = deposit.delivered.mass - deposit.floorMass - deposit.roofMass;
        if (deposit.markerIndex >= faults.markers.size() ||
            !enoughLavaIntervals(boundaries, start, faults.markers[deposit.markerIndex].firstFailure, deposit.pulses) ||
            deposit.gapVolumeCubicMeters > world::massKilograms({.mass = spread}) / densityKilogramsPerCubicMeter ||
            !validLavaResidual(deposit, onset)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool exposedOpeningMagma(const world::WorldGrid& grid, const SilicateColumnState& columns,
                                              const world::MagmaInventory& magma, const FaultState& faults,
                                              const MantleNetwork& network) {
    // Check cold deposits before replay can redistribute an overfilled channel.
    if (magma.outlets.empty() && magma.lava.empty()) {
        return true;
    }
    const auto terrain = reconstructTerrain(grid, columns.heightMeters, columns.basalDisplacementsMeters, faults,
                                            {magma.lava, network.densityKilogramsPerCubicMeter});
    if (!terrain || !*terrain) {
        return false;
    }
    // The preceding interval's wall temperature is not retained. Even
    // fully connected crystals must at least be able to carry this roof.
    const ChannelSupport strongest{network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared,
                                   maximumTensileStrengthPascals};
    for (const auto& rift : (*terrain)->rifts) {
        if (rift.lava.roofMeters > 0. && !supportsLavaRoof(rift, rift.lava.roofMeters, strongest)) {
            return false;
        }
    }
    return std::ranges::all_of(magma.outlets, [&](const auto& outlet) {
        return world::terrainColumn(**terrain, outlet.direction).surfaceHeightMeters == outlet.heightMeters;
    });
}

} // namespace derivean::simulation::planet
