#include "live-cooling-lid/fn/AdvanceLiveCoolingLid.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runLiveCoolingLidTests() {
    using namespace liveCoolingLid;
    using thermoelasticRestraint::ThermoelasticSection;

    // Unit-length and unit-thickness sections give a driver of 100 N/m.
    // The full strip has 14 sections in series, and the flaw contributes one extra
    // unit of compliance. Half of the unit-area ligament remains to be cleaved.
    constexpr LiveCoolingLidParameters parameters{1.0, 2.0, 100.0, 0.1, 0.5, 1U};
    constexpr double driver = 100.0;
    constexpr double intactStiffness = 100.0 / 14.0;
    constexpr double flawedStiffness = 100.0 / 15.0;
    const auto sample = [&](const LiveCoolingLidState& previous, double opening, double age, double cutThickness = 1.0) {
        std::array<ThermoelasticSection, 16> sections;
        sections.fill({1.0, -opening / 16.0, 0.0});
        sections[parameters.cutSectionIndex].thicknessMeters = cutThickness;
        return advanceLiveCoolingLid(previous, sections, parameters, age);
    };
    const auto closed = sample({}, 0.1, 1.0);
    const auto first = closed ? sample(*closed, 0.2, 2.0) : std::nullopt;
    const auto reloaded = first ? sample(*first, 0.22, 3.0) : std::nullopt;
    const auto second = reloaded ? sample(*reloaded, 0.26, 4.0) : std::nullopt;
    const auto disconnected = first ? advanceLiveCoolingLid(*first, {}, parameters, 3.0) : std::nullopt;
    const auto reconnected = disconnected ? sample(*disconnected, 0.22, 4.0) : std::nullopt;
    const auto exposedNotch = closed ? sample(*closed, 0.1, 2.0, 0.25) : std::nullopt;
    const auto deepenedSkin = exposedNotch ? sample(*exposedNotch, 0.1, 3.0, 1.25) : std::nullopt;
    if (!closed || !first || !reloaded || !second || !disconnected || !reconnected || !exposedNotch || !deepenedSkin) return 1;

    constexpr double tolerance = 1.0e-12;
    const auto close = [=](double actual, double expected) { return std::abs(actual - expected) < tolerance; };
    const auto closesEnergy = [=](const LiveCoolingLidState& state) {
        return std::abs(measureLiveCoolingLidEnergyResidualJoules(state)) < tolerance;
    };
    const double heldOpening = 0.22 * driver / (driver + intactStiffness + flawedStiffness);
    const double releasedOpening = 0.22 * driver / (driver + intactStiffness);
    const double stiffnessBefore = driver * (intactStiffness + flawedStiffness) / (driver + intactStiffness + flawedStiffness);
    const double stiffnessAfter = driver * intactStiffness / (driver + intactStiffness);
    const double firstElasticRelease = 0.5 * (stiffnessBefore - stiffnessAfter) * 0.2 * 0.2;

    const bool topology = closed->connected && closed->cutSection == 1 && !closed->bonds.failureAgeSeconds[0] &&
        first->bonds.failureAgeSeconds[0] == 2.0 && !first->bonds.failureAgeSeconds[1] &&
        reloaded->cutSection == first->cutSection && reloaded->bonds.failureAgeSeconds[0] == 2.0 &&
        !reloaded->bonds.failureAgeSeconds[1] && reloaded->bonds.supportForceNewtons[0] == 0.0 &&
        second->bonds.failureAgeSeconds[0] == 2.0 && second->bonds.failureAgeSeconds[1] == 4.0 &&
        second->bonds.supportForceNewtons == std::array{0.0, 0.0};
    const bool redistribution = close(reloaded->bonds.supportForceNewtons[1], intactStiffness * releasedOpening) &&
        close(reloaded->intactNeighborForceNewtons, intactStiffness * heldOpening) &&
        reloaded->bonds.supportForceNewtons[1] > reloaded->intactNeighborForceNewtons;
    const bool energy = close(first->bonds.fractureWorkJoules, 0.1) &&
        close(first->bonds.releasedMechanicalEnergyJoules, firstElasticRelease - 0.1) &&
        close(reloaded->bonds.fractureWorkJoules, first->bonds.fractureWorkJoules) &&
        close(reloaded->bonds.releasedMechanicalEnergyJoules, first->bonds.releasedMechanicalEnergyJoules) &&
        close(second->bonds.fractureWorkJoules, 0.3) && closesEnergy(*closed) && closesEnergy(*first) &&
        closesEnergy(*reloaded) && closesEnergy(*second);
    const bool unload = !disconnected->connected && disconnected->bonds.elasticEnergyJoules == 0.0 &&
        disconnected->bonds.supportForceNewtons == std::array{0.0, 0.0} && closesEnergy(*disconnected) &&
        reconnected->connected && reconnected->bonds.failureAgeSeconds == reloaded->bonds.failureAgeSeconds &&
        reconnected->bonds.supportForceNewtons == reloaded->bonds.supportForceNewtons && closesEnergy(*reconnected) &&
        !sample(*second, 0.3, 3.0);
    const bool preservesFlaw = exposedNotch->initialFlawDepthMeters == 0.5 &&
        deepenedSkin->initialFlawDepthMeters == exposedNotch->initialFlawDepthMeters &&
        exposedNotch->bonds.supportForceNewtons[0] == 0.0 && !exposedNotch->bonds.failureAgeSeconds[0] &&
        deepenedSkin->bonds.supportForceNewtons[0] > 0.0 && !deepenedSkin->bonds.failureAgeSeconds[0] &&
        closesEnergy(*exposedNotch) && closesEnergy(*deepenedSkin);
    std::printf("[live-lid] topology=%d redistribution=%d energy=%d unload=%d fixed flaw=%d\n",
        topology, redistribution, energy, unload, preservesFlaw);
    return topology && redistribution && energy && unload && preservesFlaw ? 0 : 1;
}

} // namespace derivean::simulation::test
