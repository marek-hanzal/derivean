#pragma once

#include "SimulationTestSupport.hpp"
#include "insert-motion/fn/FaceMotion.hpp"
#include "world-layout/fn/PulseSupport.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

namespace derivean::simulation::test::pulses {
using namespace world;
using namespace magma::inserts;
constexpr std::array axes{Vector3Double{1., 0., 0.}, Vector3Double{0., 1., 0.}, Vector3Double{0., 0., 1.}};

inline FacePulse incident() {
    // Exact integer fixture, independent of the quantizer and equation of state.
    FacePulse pulse{.06, .08, 2000., 1., 2000., 1440, {120, 0, 0}, {}, axes[0], .125};
    for (auto axis : {axes[1], axes[2]}) {
        for (double sign : {-1., 1.}) {
            pulse.planes.push_back({scaleVector(axis, sign), .05});
        }
    }
    return pulse;
}

inline void checkSplit(int& failures) {
    auto pulse = incident();
    std::optional<FacePulse> selected;
    std::vector<FacePulse> residual;
    // Rotate the cut about the normal. Its edge bisects the square along
    // a diagonal. The other five planes are strictly outside the slab.
    const auto diagonal = normalizeVector({0., 1., 1.});
    const MetricCube cube{addVectors({.07, 0., 0.}, scaleVector(diagonal, .1)),
                          {axes[0], diagonal, computeCrossProduct(axes[0], diagonal)},
                          .2};
    requireSimulationCondition(failures,
                               splitPulse(pulse, cube, residual, selected) && selected && residual.size() == 1 &&
                                   selected->kineticEnergy == 720 && residual.front().kineticEnergy == 720 &&
                                   selected->momentum[0] == 60 && residual.front().momentum[0] == 60 &&
                                   containsPulsePoint(*selected, {.07, .02, .02}) &&
                                   !containsPulsePoint(*selected, {.07, -.02, -.02}) &&
                                   containsPulsePoint(residual.front(), {.07, -.02, -.02}),
                               "Oblique extraction keeps each half of a directional face exactly once");
}

inline void checkSharedEmitter(int& failures, const MaterialInventory& inventory, double radius) {
    std::size_t participants = 0;
    for (const auto& [root, layout] : inventory.layouts) {
        for (const auto& insert : layout.inserts) {
            if (insert.cube.centerMeters.coordinateX != radius) {
                continue;
            }
            ++participants;
            const auto view = materialAt(inventory, root);
            const auto& original = view.portions[layout.background.ordinals.front()].origin;
            const auto& incoming = view.portions[insert.fill.ordinals.front()].origin;
            const double offset = original.root[2] == incoming.root[2] ? -.025 : .025;
            const auto covers = [&](double position) {
                return std::ranges::count_if(insert.outgoing, [&](const auto& pulse) {
                    return containsPulsePoint(pulse, {radius + position, .063, 0.});
                });
            };
            requireSimulationCondition(failures, covers(offset) == 1 && covers(-offset) == 0,
                                       "Each root emits only its part of the shared tangential face");
        }
    }
    requireSimulationCondition(failures, participants == 2, "Two actual roots resolve a shared emitter");
}

inline void checkContact(int& failures) {
    InsertSystem system;
    system.portions.resize(3);
    auto& first = system.portions[1].state;
    first.densityKilogramsPerCubicMeter = 3.;
    first.soundSpeedMetersPerSecond = 2000.;
    auto& second = system.portions[2].state;
    second.densityKilogramsPerCubicMeter = 1. / 3.;
    second.soundSpeedMetersPerSecond = 2000.;
    auto& body = system.bodies.emplace_back();
    body.cube = {{.14, .05, 0.}, axes, .1};
    body.contacts.push_back({1, 0, 0, false});
    std::vector<FacePulse> pulses;
    // The front moves to x=.10. Half its width and half the aperture
    // reach x=.09. For impedance ratio 3, R_p=1/2, R_E=1/4.
    requireSimulationCondition(failures, travel(pulses, incident(), 1.e-5, system, 0),
                               "Scatter the illuminated quarter of a face");
    const auto sample = [&](Vector3Double position) {
        double pressure = 0.;
        double velocity = 0.;
        for (const auto& pulse : pulses) {
            if (containsPulsePoint(pulse, position)) {
                pressure += pulse.pressureChangePascals;
                velocity += pulse.normal.coordinateX * pulse.normalSpeedMetersPerSecond;
            }
        }
        return std::pair{pressure, velocity};
    };
    QuantityCount energy{};
    QuantityCount momentum{};
    QuantityCount reflected{};
    QuantityCount impulse{};
    for (const auto& pulse : pulses) {
        energy += pulse.kineticEnergy;
        momentum += pulse.momentum[0];
        if (pulse.normal.coordinateX < 0.) {
            reflected += pulse.kineticEnergy;
            impulse += pulse.momentum[0];
        }
    }
    requireSimulationCondition(failures,
                               energy == 1440 && momentum == 120 && reflected == 90 && impulse == -15 &&
                                   sample({.095, -.025, 0.}) == std::pair{2000., 1.} &&
                                   sample({.095, .025, 0.}) == std::pair{3000., .5} &&
                                   sample({.085, .025, 0.}) == std::pair{3000., .5},
                               "Reflected and incoming velocities oppose while pressures add on the illuminated side");
    body.cube.centerMeters.coordinateY = 0.;
    body.cut = CarriedCut{{0., 6000., 0.}, 0., true};
    body.contacts.push_back({2, 0, 0, true});
    pulses.clear();
    requireSimulationCondition(failures, travel(pulses, incident(), 1.e-5, system, 0),
                               "Match both impedances on a curved two-owner face");
    const auto lower = sample({.095, -.025, 0.});
    const auto upper = sample({.095, .025, 0.});
    requireSimulationNear(failures, "Threefold impedance", lower.first, 3000., 1.e-9, "Pa");
    requireSimulationNear(failures, "One-third impedance", upper.first, 1000., 1.e-9, "Pa");
    requireSimulationNear(failures, "Transmitted normal velocity", upper.second, 1.5, 1.e-12, "m/s");
}
} // namespace derivean::simulation::test::pulses
