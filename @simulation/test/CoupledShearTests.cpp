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
    const auto& work = state.work;
    return near(work.drivingWorkJoulesPerMeter + work.confinementWorkJoulesPerMeter,
        work.elasticEnergyJoulesPerMeter + work.fractureWorkJoulesPerMeter + work.frictionHeatJoulesPerMeter +
        work.releasedMechanicalEnergyJoulesPerMeter);
}

} // namespace

int runCoupledShearTests() {
    using namespace shearFracture;
    constexpr double stiffness = 100.0;
    constexpr double toughness = 0.01;
    constexpr std::array loading{ShearContactLoading{2.0, 0.60, 1.0, {10.0, 80.0}},
        ShearContactLoading{2.0, -0.45, -1.0, {11.0, 80.0}}};
    const auto held = advanceCoupledShear({}, loading, stiffness, toughness, 1.0, true);
    auto stronger = loading;
    stronger[1].frictionLimitsPascals[0] = 12.5;
    const auto belowSeparationWork = advanceCoupledShear({}, stronger, stiffness, toughness, 1.0);
    const auto released = advanceCoupledShear({}, loading, stiffness, toughness, 1.0);
    // Each band has unit area per metre of strike. Intact equilibrium gives 200u = 210 - 400u.
    // After only primary shallow slip it gives 200u = 160 - 300u, leaving 13 Pa on the neighbor.
    // Its separate 12.5 Pa case loses 0.0015625 J/m after friction, below the 0.01 J/m surface cost.
    const bool transfer = near(held.supportOffsetMeters, 0.35) && near(held.contacts[1].bands[0].stressPascals, -10.0) &&
        !held.contacts[0].bands[0].fractureAgeSeconds && !held.contacts[1].bands[0].fractureAgeSeconds &&
        near(held.work.drivingWorkJoulesPerMeter, 19.5) &&
        near(belowSeparationWork.supportOffsetMeters, 0.32) &&
        near(belowSeparationWork.contacts[1].bands[0].stressPascals, -13.0) &&
        !belowSeparationWork.contacts[1].bands[0].fractureAgeSeconds &&
        near(belowSeparationWork.work.elasticEnergyJoulesPerMeter, 16.35) &&
        near(belowSeparationWork.work.frictionHeatJoulesPerMeter, 1.8) &&
        near(belowSeparationWork.work.releasedMechanicalEnergyJoulesPerMeter, 1.34);

    const bool cascade = released.contacts[0].bands[0].fractureAgeSeconds == 1.0 &&
        released.contacts[1].bands[0].fractureAgeSeconds == 1.0 &&
        !released.contacts[0].bands[1].fractureAgeSeconds && !released.contacts[1].bands[1].fractureAgeSeconds &&
        near(released.supportOffsetMeters, 0.315) && near(released.contacts[1].bands[0].stressPascals, -11.0) &&
        near(released.contacts[1].bands[1].stressPascals, -13.5) &&
        near(released.work.fractureWorkJoulesPerMeter, 2.0 * toughness);
    const auto sampled = advanceCoupledShear({}, loading, stiffness, toughness, std::nullopt);
    auto growing = loading;
    growing[1].sharedSolidDepthMeters = 3.0;
    growing[1].imposedOffsetMeters = -0.55;
    const auto next = advanceCoupledShear(released, growing, stiffness, toughness, 2.0);
    const auto detached = advanceCoupledShear(next, {}, stiffness, toughness, 3.0);
    const auto reattached = advanceCoupledShear(detached, growing, stiffness, toughness, 4.0);
    const bool history = sampled == held && next.contacts[1].bands[0].fractureAgeSeconds == 1.0 &&
        next.contacts[1].bands[0].slipMeters < released.contacts[1].bands[0].slipMeters &&
        detached.work.elasticEnergyJoulesPerMeter == 0.0 && detached.contacts[1].bands[0].stressPascals == 0.0 &&
        reattached.contacts[1].bands[0].fractureAgeSeconds == 1.0 &&
        reattached.work.fractureWorkJoulesPerMeter == released.work.fractureWorkJoulesPerMeter;
    const bool balanced = energyCloses(held) && energyCloses(belowSeparationWork) && energyCloses(released) &&
        energyCloses(next) && energyCloses(detached) && energyCloses(reattached);
    std::printf("[coupled-shear] transfer=%d threshold and cascade=%d history=%d energy=%d\n",
        transfer, cascade, history, balanced);
    return transfer && cascade && history && balanced ? 0 : 1;
}

} // namespace derivean::simulation::test
