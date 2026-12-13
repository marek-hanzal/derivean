#include "SimulationTestSupport.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-flux/fn/UniformTransport.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::test {

int runMantleTransportTests() {
    int failures{};
    planet::MantleNetwork network;
    network.densityKilogramsPerCubicMeter = 1.;
    network.edges.push_back({0, 1, 0, 3});
    network.referenceSurfaceMassCounts.resize(2);
    network.faces = {{0, 1}, {2, 3}, {4, 5}, {6, 7}, {0, 2}, {1, 3}, {2, 4}, {3, 5}, {4, 6}, {5, 7}};
    planet::MantleWorkspace workspace;
    planet::MantleFlow flow;
    const auto run = [&](double seconds, const std::array<double, 3>& rates, double freeKilograms) {
        workspace.surfaceKilograms = {freeKilograms};
        std::array<double, 8> masses;
        masses.fill(4.);
        return planet::settleCirculation(network, masses, rates, seconds, workspace, &flow);
    };

    // Four 4 kg stocks, 4 kg/s, one second. Backward Euler replaces
    // half of each stock. Neither a lateral nor a radial face is double used.
    constexpr world::QuantityCount unit = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);
    const auto half = 2 * unit;
    for (int direction : {1, -1}) {
        const auto amount = direction * half;
        const std::vector<world::QuantityCount> expected{-amount, amount, 0, 0, amount, -amount, 0, 0, 0, 0};
        requireSimulationCondition(failures,
                                   run(1., {4. * direction, 0., 0.}, 0.) && workspace.faceMassCounts == expected &&
                                       !flow.surfaceTransfers[0],
                                   "One closed ring, both orientations, signed 2 kg on four faces");
    }

    // Surface request and upper ring both draw 4 kg at stock 6.
    // The tightest corner permits 4/(4+8) of each request.
    requireSimulationCondition(failures, run(1., {0., 0., 4.}, 4.), "Share a donor with the free surface");
    const auto surface = flow.surfaceTransfers[0];
    requireSimulationNear(failures, "4 kg reservoir with two competing withdrawals",
                          world::massKilograms({.mass = surface}), 4. / 3., std::ldexp(1., -world::massFractionBits),
                          "kg");
    const std::vector<world::QuantityCount> coupled{0, 0, -surface, 2 * surface, 0, 0, 0, 0, surface, -surface};
    requireSimulationCondition(failures, workspace.faceMassCounts == coupled, "Only the free boundary changes mass");

    workspace.opening.assign(8, world::makeBalance(4., 40.).value());
    workspace.opening[6] = world::makeBalance(4., 120.).value();
    requireSimulationCondition(
        failures,
        world::transportUniformStocks(network.faces, coupled, workspace.opening, workspace.result, &flow.transfers) &&
            workspace.result[6].mass == 4 * unit - surface && workspace.result[7].mass == 4 * unit + surface &&
            workspace.result[4] == workspace.opening[4] && workspace.result[5] == workspace.opening[5] &&
            workspace.result[6].internalEnergy + workspace.result[7].internalEnergy ==
                workspace.opening[6].internalEnergy + workspace.opening[7].internalEnergy,
        "An outgoing cold parcel is drawn before the hot receipt and both quantities close exactly");

    // Independent analytic residence curve 1-exp(-t) after one turnover.
    // Repeated implicit steps approach it from below, first order in step size.
    double previous = 1.;
    for (const int steps : {8, 16, 32, 64}) {
        const bool settled = run(1. / steps, {4., 0., 0.}, 0.);
        const auto moved = world::massKilograms({.mass = workspace.faceMassCounts[4]});
        const auto error = std::pow(1. - moved / 4., steps) - std::exp(-1.);
        requireSimulationCondition(failures, settled && error > 0. && error < 0.53 * previous,
                                   "Halving the step reduces the opening tracer error by nearly half");
        previous = error;
    }
    requireSimulationCondition(failures,
                               run(1.e12, {4., 4., -4.}, 0.) &&
                                   world::transportUniformStocks(network.faces, workspace.faceMassCounts,
                                                                 workspace.opening, workspace.result) &&
                                   std::ranges::all_of(workspace.result,
                                                       [&](const auto& stock) {
                                                           return stock.mass == 4 * unit;
                                                       }),
                               "Overlapping rings after a trillion turnovers cannot overdraft, including counterflow");
    requireSimulationCondition(failures, !run(1., {0., INFINITY, 0.}, 0.) && !run(1., {}, NAN),
                               "Refuse a nonfinite ring or free-surface demand");
    return failures;
}

} // namespace derivean::simulation::test
