#include "post-impact-lid-transport/fn/ComputeLidSubstrateExchange.hpp"
#include "shear-fracture/fn/AdvanceCoupledShear.hpp"
#include "shear-rim/fn/ReadShearRim.hpp"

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
    return near(work.drivingWorkJoules + work.confinementWorkJoules,
                work.elasticEnergyJoules + work.gravitationalEnergyJoules + work.fractureWorkJoules +
                    work.frictionHeatJoules + work.releasedMechanicalEnergyJoules);
}

[[nodiscard]] bool verifiesClosedRim() {
    using namespace shearFracture;
    constexpr double stiffness = 100.0;
    constexpr double toughness = 0.01;
    constexpr ShearContactLoading unitSide{2.0, 1.0, 1.0, {5.0, 5.0}, 1.0};
    constexpr ShearContactLoading doubleSide{2.0, -1.0, -1.0, {5.0, 5.0}, 2.0};
    constexpr std::array<ShearContactLoading, maximumCoupledShearContacts> perimeter{unitSide, unitSide, unitSide,
                                                                                     unitSide, doubleSide};
    const auto intact = advanceCoupledShear({}, perimeter, stiffness, toughness, std::nullopt);
    const auto openRim = advanceCoupledShear({}, perimeter, stiffness, toughness, 1.0, true);
    const auto cutRim = advanceCoupledShear({}, perimeter, stiffness, toughness, 1.0);
    const auto openRimReading = readShearRim(openRim);
    const auto cutRimReading = readShearRim(cutRim);
    // Area is 12 m² around the rim, 4 m² in the shared support and 2 m² at the locked control side.
    // The intact, one-side-held and fully sliding force balances give 1200/1600, 250/600 and 60/400 m.
    const bool closure = near(intact.supportOffsetMeters, 0.75) && near(openRim.supportOffsetMeters, 250.0 / 600.0) &&
                         near(cutRim.supportOffsetMeters, 0.15) && openRimReading.throughCutContactCount == 4 &&
                         !openRimReading.throughCutAgeSeconds && cutRimReading.throughCutContactCount == 5 &&
                         cutRimReading.throughCutAgeSeconds == 1.0 &&
                         near(cutRim.work.fractureWorkJoules, 12.0 * toughness);
    if (!closure) {
        return false;
    }

    auto loadedAgain = perimeter;
    for (auto& side : loadedAgain) {
        side.imposedOffsetMeters *= 1.25;
        side.frictionLimitsPascals.fill(6.0);
    }
    const auto moved = advanceCoupledShear(cutRim, loadedAgain, stiffness, toughness, 2.0);
    const auto movedRimReading = readShearRim(moved);
    auto partlySolid = perimeter;
    partlySolid.front().sharedSolidDepthMeters = 0.0;
    const auto interrupted = advanceCoupledShear(moved, partlySolid, stiffness, toughness, 3.0);
    return movedRimReading.throughCutAgeSeconds == 1.0 && near(moved.supportOffsetMeters, 0.18) &&
           moved.contacts.front().bands.front().slipMeters > cutRim.contacts.front().bands.front().slipMeters &&
           moved.work.fractureWorkJoules == cutRim.work.fractureWorkJoules &&
           !readShearRim(interrupted).throughCutAgeSeconds && energyCloses(intact) && energyCloses(openRim) &&
           energyCloses(cutRim) && energyCloses(moved) && energyCloses(interrupted);
}

[[nodiscard]] bool verifiesSubstrateSupport() {
    using namespace postImpact;
    using namespace shearFracture;
    constexpr double centralArea = 2.0;
    constexpr double surroundingArea = 6.0;
    constexpr double relativeOffset = 0.4;
    const auto exchange = computeLidSubstrateExchange(centralArea, surroundingArea, relativeOffset);
    const auto reversed = computeLidSubstrateExchange(centralArea, surroundingArea, -relativeOffset);
    const bool volumePreserved = near(exchange.centralVolumeChangeCubicMetersPerSquareMeter, 0.30) &&
                                 near(exchange.surroundingVolumeChangeCubicMetersPerSquareMeter, -0.10) &&
                                 near(centralArea * exchange.centralVolumeChangeCubicMetersPerSquareMeter +
                                          surroundingArea * exchange.surroundingVolumeChangeCubicMetersPerSquareMeter,
                                      0.0) &&
                                 near(reversed.centralVolumeChangeCubicMetersPerSquareMeter, -0.30) &&
                                 near(reversed.surroundingVolumeChangeCubicMetersPerSquareMeter, 0.10);

    constexpr std::array<ShearContactLoading, maximumCoupledShearContacts> loading{
        ShearContactLoading{2.0, 0.60, 1.0, {100.0, 100.0}, 1.0}};
    // With a 200 N/m gravitational spring in parallel with the elastic support,
    // the intact contact gives 200(0.6 - u) = (200 + 200)u.
    const auto held = advanceCoupledShear({}, loading, 100.0, 0.01, std::nullopt, false, 200.0);
    return volumePreserved && near(held.supportOffsetMeters, 0.20) && near(held.work.gravitationalEnergyJoules, 4.0) &&
           near(held.work.elasticEnergyJoules, 20.0) && near(held.work.drivingWorkJoules, 24.0) && energyCloses(held);
}

} // namespace

int runCoupledShearTests() {
    using namespace shearFracture;
    constexpr double stiffness = 100.0;
    constexpr double toughness = 0.01;
    constexpr std::array<ShearContactLoading, maximumCoupledShearContacts> loading{
        ShearContactLoading{2.0, 0.60, 1.0, {10.0, 80.0}, 1.0},
        ShearContactLoading{2.0, -0.45, -1.0, {11.0, 80.0}, 1.0}};
    const auto held = advanceCoupledShear({}, loading, stiffness, toughness, 1.0, true);
    auto stronger = loading;
    stronger[1].frictionLimitsPascals[0] = 12.5;
    const auto belowSeparationWork = advanceCoupledShear({}, stronger, stiffness, toughness, 1.0);
    const auto released = advanceCoupledShear({}, loading, stiffness, toughness, 1.0);
    // Each band has unit area per metre of strike. Intact equilibrium gives 200u = 210 - 400u.
    // After only primary shallow slip it gives 200u = 160 - 300u, leaving 13 Pa on the neighbor.
    // Its separate 12.5 Pa case loses 0.0015625 J after friction, below the 0.01 J surface cost.
    const bool transfer =
        near(held.supportOffsetMeters, 0.35) && near(held.contacts[1].bands[0].stressPascals, -10.0) &&
        !held.contacts[0].bands[0].fractureAgeSeconds && !held.contacts[1].bands[0].fractureAgeSeconds &&
        near(held.work.drivingWorkJoules, 19.5) && near(belowSeparationWork.supportOffsetMeters, 0.32) &&
        near(belowSeparationWork.contacts[1].bands[0].stressPascals, -13.0) &&
        !belowSeparationWork.contacts[1].bands[0].fractureAgeSeconds &&
        near(belowSeparationWork.work.elasticEnergyJoules, 16.35) &&
        near(belowSeparationWork.work.frictionHeatJoules, 1.8) &&
        near(belowSeparationWork.work.releasedMechanicalEnergyJoules, 1.34);

    const bool cascade =
        released.contacts[0].bands[0].fractureAgeSeconds == 1.0 &&
        released.contacts[1].bands[0].fractureAgeSeconds == 1.0 && !released.contacts[0].bands[1].fractureAgeSeconds &&
        !released.contacts[1].bands[1].fractureAgeSeconds && near(released.supportOffsetMeters, 0.315) &&
        near(released.contacts[1].bands[0].stressPascals, -11.0) &&
        near(released.contacts[1].bands[1].stressPascals, -13.5) &&
        near(released.work.fractureWorkJoules, 2.0 * toughness);
    const auto sampled = advanceCoupledShear({}, loading, stiffness, toughness, std::nullopt);
    auto growing = loading;
    growing[1].sharedSolidDepthMeters = 3.0;
    growing[1].imposedOffsetMeters = -0.55;
    const auto next = advanceCoupledShear(released, growing, stiffness, toughness, 2.0);
    const auto detached = advanceCoupledShear(next, {}, stiffness, toughness, 3.0);
    const auto reattached = advanceCoupledShear(detached, growing, stiffness, toughness, 4.0);
    const bool history = sampled == held && next.contacts[1].bands[0].fractureAgeSeconds == 1.0 &&
                         next.contacts[1].bands[0].slipMeters < released.contacts[1].bands[0].slipMeters &&
                         detached.work.elasticEnergyJoules == 0.0 &&
                         detached.contacts[1].bands[0].stressPascals == 0.0 &&
                         reattached.contacts[1].bands[0].fractureAgeSeconds == 1.0 &&
                         reattached.work.fractureWorkJoules == released.work.fractureWorkJoules;
    const bool balanced = energyCloses(held) && energyCloses(belowSeparationWork) && energyCloses(released) &&
                          energyCloses(next) && energyCloses(detached) && energyCloses(reattached);
    const bool closedRim = verifiesClosedRim();
    const bool substrateSupport = verifiesSubstrateSupport();
    std::printf("[coupled-shear] transfer=%d threshold and cascade=%d history=%d energy=%d closed rim and motion=%d "
                "substrate=%d\n",
                transfer, cascade, history, balanced, closedRim, substrateSupport);
    return transfer && cascade && history && balanced && closedRim && substrateSupport ? 0 : 1;
}

} // namespace derivean::simulation::test
