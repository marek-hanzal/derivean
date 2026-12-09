#include "shear-fracture/fn/AdvanceCoupledShear.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

[[nodiscard]] bool near(double actual, double expected) {
    return std::abs(actual - expected) < 1e-12 * std::max(1.0, std::abs(expected));
}

[[nodiscard]] bool energyCloses(const shearFracture::CoupledShearReading& state) {
    return near(state.drivingWorkJoulesPerSquareMeter, state.elasticEnergyJoulesPerSquareMeter +
        state.fractureWorkJoulesPerSquareMeter + state.frictionHeatJoulesPerSquareMeter +
        state.releasedMechanicalEnergyJoulesPerSquareMeter);
}

} // namespace

int runCoupledShearTests() {
    using shearFracture::advanceCoupledShear;
    constexpr double stiffness = 100.0;
    constexpr double toughness = 0.5;
    constexpr std::array limits{10.0, 30.0};
    const auto held = advanceCoupledShear({}, 0.4, stiffness, limits, toughness, std::nullopt);
    const auto released = advanceCoupledShear({}, 0.4, stiffness, limits, toughness, 1.0);
    // With the top at 10 Pa, the common support balances (10 + 100x) / 2 = 100(0.4 - x).
    const bool transfer = !held.bands.front().fractureAgeSeconds && near(held.bands.back().stressPascals, 20.0) &&
        released.bands.front().fractureAgeSeconds == 1.0 && !released.bands.back().fractureAgeSeconds &&
        near(released.bands.front().stressPascals, 10.0) && near(released.bands.front().slipMeters, 2.0 / 15.0) &&
        near(released.bands.back().stressPascals, 70.0 / 3.0) &&
        near(released.deeperStressChangeAtShallowFracturePascals, 10.0 / 3.0) &&
        near(released.drivingWorkJoulesPerSquareMeter, 4.0) &&
        near(released.elasticEnergyJoulesPerSquareMeter, 3.0) &&
        near(released.frictionHeatJoulesPerSquareMeter, 2.0 / 3.0) &&
        near(released.fractureWorkJoulesPerSquareMeter, 0.25) &&
        near(released.releasedMechanicalEnergyJoulesPerSquareMeter, 1.0 / 12.0);

    const auto next = advanceCoupledShear(released, 0.45, stiffness, limits, toughness, 2.0);
    const auto both = advanceCoupledShear(next, 0.8, stiffness, limits, toughness, 3.0);
    const bool history = !next.bands.back().fractureAgeSeconds && next.bands.front().slipMeters > released.bands.front().slipMeters &&
        both.bands.front().fractureAgeSeconds == 1.0 && both.bands.back().fractureAgeSeconds == 3.0 &&
        near(both.bands.front().stressPascals, 10.0) && near(both.bands.back().stressPascals, 30.0) &&
        near(both.fractureWorkJoulesPerSquareMeter, 0.5);

    const auto reversed = advanceCoupledShear(both, -0.5, stiffness, limits, toughness, 4.0);
    auto subdivided = both;
    for (int step = 1; step <= 16; ++step) {
        subdivided = advanceCoupledShear(subdivided, std::lerp(0.8, -0.5, step / 16.0), stiffness, limits, toughness, 4.0);
    }
    const auto relaxed = advanceCoupledShear(both, 0.8, stiffness, {5.0, 15.0}, toughness, 4.0);
    const auto detached = shearFracture::unloadCoupledShear(relaxed);
    const auto reattached = advanceCoupledShear(detached, -0.5, stiffness, limits, toughness, 5.0);
    const bool balanced = energyCloses(held) && energyCloses(released) && energyCloses(next) && energyCloses(both) &&
        energyCloses(reversed) && energyCloses(subdivided) && energyCloses(relaxed) && energyCloses(detached) &&
        energyCloses(reattached) && near(reversed.bands.front().stressPascals, -10.0) &&
        near(reversed.bands.back().stressPascals, -30.0) &&
        near(reversed.frictionHeatJoulesPerSquareMeter, subdivided.frictionHeatJoulesPerSquareMeter) &&
        near(reversed.bands.front().slipMeters, subdivided.bands.front().slipMeters) &&
        near(reversed.bands.back().slipMeters, subdivided.bands.back().slipMeters) &&
        near(relaxed.drivingWorkJoulesPerSquareMeter, both.drivingWorkJoulesPerSquareMeter) &&
        relaxed.releasedMechanicalEnergyJoulesPerSquareMeter > both.releasedMechanicalEnergyJoulesPerSquareMeter &&
        detached.elasticEnergyJoulesPerSquareMeter == 0.0 && reattached.bands.front().fractureAgeSeconds == 1.0 &&
        reattached.bands.back().fractureAgeSeconds == 3.0;
    std::printf("[coupled-shear] transfer=%d history=%d energy and reversal=%d\n", transfer, history, balanced);
    return transfer && history && balanced ? 0 : 1;
}

} // namespace derivean::simulation::test
