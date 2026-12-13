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

inline auto axialSample(const std::vector<FacePulse>& pulses, Vector3Double position) {
    double pressure = 0.;
    double velocity = 0.;
    for (const auto& pulse : pulses) {
        if (containsPulsePoint(pulse, position)) {
            pressure += pulse.pressureChangePascals;
            velocity += pulse.normal.coordinateX * pulse.normalSpeedMetersPerSecond;
        }
    }
    return std::pair{pressure, velocity};
}

inline void checkTouchingEmitter(int& failures) {
    InsertSystem midpoint;
    midpoint.portions.resize(3);
    for (auto& portion : midpoint.portions) {
        portion.state.densityKilogramsPerCubicMeter = 1.;
        portion.state.soundSpeedMetersPerSecond = 2000.;
    }
    midpoint.portions.back().state.densityKilogramsPerCubicMeter = 3.;
    midpoint.bodies.push_back({{{}, axes, .124999}, {}, {{1, 0, 0, false}}, 1.});
    midpoint.bodies.push_back({{{.125, 0., 0.}, axes, .125}, {}, {{2, 0, 1, false}}});
    auto final = midpoint;
    auto& source = final.bodies.front();
    source.cube.edgeMeters = .125;
    source.contacts.front().sweepCubicMeters = .125 * .125 * .125 - .124998 * .124998 * .124998;
    const auto emitAcross = [&](double gap, double remaining) {
        midpoint.bodies.back().cube.centerMeters.coordinateX = .125 + gap;
        final.bodies.back().cube.centerMeters.coordinateX = .125 + gap;
        Outgoing outgoing;
        auto& pulses = outgoing[{0, 0}];
        requireSimulationCondition(failures, emit(outgoing, midpoint, final, {}, 1.e-6, remaining),
                                   "Emit toward a threefold impedance");
        return std::move(pulses);
    };
    for (const double gap : {0., 1.e-7}) {
        const auto pulses = emitAcross(gap, 1.e-6);
        const auto transmitted = axialSample(pulses, {.0655, 0., 0.});
        const auto reflected = axialSample(pulses, {.0595, 0., 0.});
        const auto* label = gap == 0. ? "Touching faces at x=.0655" : "100 nm gap at x=.0655";
        requireSimulationNear(failures, label, transmitted.first, 3000., 1.e-9, "Pa");
        requireSimulationNear(failures, label, transmitted.second, .5, 1.e-12, "m/s");
        requireSimulationNear(failures, "Returning wave at x=.0595", reflected.first, 1000., 1.e-9, "Pa");
        requireSimulationNear(failures, "Returning wave at x=.0595", reflected.second, -.5, 1.e-12, "m/s");
    }

    // Stop immediately after emission so the transmitted tail is exactly
    // on the wall. A new receiver impedance would expose a second scatter.
    const auto pulses = emitAcross(0., 0.);
    const auto entering = std::ranges::find_if(pulses, [](const auto& pulse) {
        return containsPulsePoint(pulse, {.0635, 0., 0.});
    });
    midpoint.portions.back().state.densityKilogramsPerCubicMeter = 6.;
    std::vector<FacePulse> continued;
    requireSimulationCondition(
        failures, entering != pulses.end() && travel(continued, *entering, 1.e-6, midpoint, 0) && continued.size() == 1,
        "Propagate a transmitted pulse once through the same entrance");
    const auto after = axialSample(continued, {.0655, 0., 0.});
    requireSimulationNear(failures, "Continued pressure", after.first, 3000., 1.e-9, "Pa");
    requireSimulationNear(failures, "Continued normal velocity", after.second, .5, 1.e-12, "m/s");
}

inline void checkContact(int& failures) {
    checkTouchingEmitter(failures);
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
        return axialSample(pulses, position);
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
    // The entire face at x=.09 belongs to the denser owner. At 7 us
    // the front has reached x=.094, just short of the buried x=.095 cut.
    body.cut = CarriedCut{{6000., 0., 0.}, 6000. * 6000. - 5999.955 * 5999.955, true};
    pulses.clear();
    requireSimulationCondition(failures, travel(pulses, incident(), 7.e-6, system, 0), "Resolve the front owner only");
    const auto earlier = sample({.088, 0., 0.});
    requireSimulationNear(failures, "Reflection before reaching the buried cut", earlier.first, 3000., 1.e-9, "Pa");
    requireSimulationNear(failures, "Normal velocity before reaching the buried cut", earlier.second, .5, 1.e-12,
                          "m/s");
    const auto into = std::ranges::find_if(pulses, [](const auto& pulse) {
        return containsPulsePoint(pulse, {.093, 0., 0.});
    });
    std::vector<FacePulse> continued;
    requireSimulationCondition(failures,
                               into != pulses.end() && !travel(continued, *into, 3.e-6, system, 0) && continued.empty(),
                               "Continuing a transmitted ray cannot skip its internal interface");
    pulses.clear();
    requireSimulationCondition(failures, !travel(pulses, incident(), 1.e-5, system, 0) && pulses.empty(),
                               "Reject a second scattering instead of reflecting a buried impedance at the front");
    requireSimulationCondition(failures, !travel(pulses, incident(), 1.e-3, system, 0) && pulses.empty(),
                               "A long observation cannot skip a buried interface before coarsening");
    body.cut->inside = false;
    requireSimulationCondition(failures, travel(pulses, incident(), 7.e-6, system, 0), "Reverse the buried cut");
    requireSimulationNear(failures, "Reversed owner on the entire entrance face", sample({.088, 0., 0.}).first, 1000.,
                          1.e-9, "Pa");
    body.cut->inside = true;
    pulses.clear();
    // With c2 two fifths of c1 the same first impedance gives the same
    // reflection, but transmission has only reached x=.094 at 10 us.
    first.densityKilogramsPerCubicMeter = 7.5;
    first.soundSpeedMetersPerSecond = 800.;
    requireSimulationCondition(failures, travel(pulses, incident(), 1.e-5, system, 0),
                               "Use the transmitted speed to decide whether the hidden interface was reached");
    const auto axial = sample({.082, 0., 0.});
    requireSimulationNear(failures, "Reflection at x=.082 before the first internal return", axial.first, 3000., 1.e-9,
                          "Pa");
    requireSimulationNear(failures, "Normal velocity at x=.082 before the first internal return", axial.second, .5,
                          1.e-12, "m/s");
}
} // namespace derivean::simulation::test::pulses
