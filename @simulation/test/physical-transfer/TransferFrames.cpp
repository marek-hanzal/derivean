#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"
#include <array>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace transfer;

void checkMixtureReference(int& failures, const interval::IntervalPosition& position) {
    for (const double shift : {0.0, 100.0, -100.0}) {
        const double first = 10 + shift;
        const double second = -10 + shift;
        const std::array stocks{TransferStock{1, {{{1, 1}, {2, 1}}, first + second}}, TransferStock{2, {}}};
        const std::array requests{TransferRequest{1, position, 1, 2, {{{1, 1}}, first}}};
        const auto result = resolveTransfers(stocks, requests);
        const auto inputs =
            "Separate 1 kg A (+10 J) and 1 kg B (-10 J), common reference shift " + std::to_string(shift) + " J/kg";
        requireSimulationCondition(
            failures,
            result && result->stocks[0].amount.internalEnergyJoules == second &&
                result->stocks[1].amount.internalEnergyJoules == first &&
                result->stocks[0].amount.components == std::vector<world::ComponentMass>{{1, 0}, {2, 1}} &&
                result->stocks[1].amount.components == std::vector<world::ComponentMass>{{1, 1}} &&
                result->balance.before == result->balance.after,
            inputs.c_str());
    }
}

void checkEnergyBound(int& failures, const interval::IntervalPosition& position) {
    for (const double shift : {0.0, -100.0, 100.0}) {
        const std::array stocks{TransferStock{1, {{{1, 2}}, 10 + 2 * shift}}, TransferStock{2, {{{1, 1}}, shift}}};
        const MinimumInternalEnergy minimum = [shift](std::uint64_t, std::span<const world::ComponentMass> remaining) {
            return shift * remaining.front().kilograms;
        };
        std::array flows{TransferRequest{1, position, 1, 2, {{{1, 1}}, 5 + shift}},
                         TransferRequest{2, position, 1, 2, {{}, 5}}};
        const auto result = resolveTransfers(stocks, flows, {}, minimum);
        requireSimulationCondition(failures,
                                   result && result->stocks[0].amount.internalEnergyJoules == shift &&
                                       result->stocks[1].amount.internalEnergyJoules == 10 + 2 * shift,
                                   "A law can withdraw 5 J after moving 1 kg in every energy reference");
        flows.back().amount.internalEnergyJoules += 1;
        const auto invalid = resolveTransfers(stocks, flows, {}, minimum);
        requireSimulationCondition(failures, !invalid && invalid.error().contains("overdrawn"),
                                   "The same law rejects withdrawing 6 J after moving 1 kg");
    }
}

void checkRelativeMotion(int& failures, const interval::IntervalPosition& position) {
    for (const double shift : {0.0, -10000.0, 10000.0}) {
        const double first = shift + 1;
        const double second = shift - 3;
        const std::array stocks{TransferStock{1, {{{1, 1}, {2, 1}}, 6, {2 * first, 0, 0}}},
                                TransferStock{2, {{{2, 1}}, 7, {second, 0, 0}}}};
        const std::array requests{TransferRequest{1, position, 1, 2, {{{1, 0.25}, {2, 0.75}}, 3, {first, 0, 0}}}};
        const auto result = resolveTransfers(stocks, requests).value();
        // Two equal 1 kg parcels move at +/-2 m/s relative to their common centre of mass.
        // Each releases 2 J. The unmixed remainder keeps its original specific internal energy.
        const TransferAmount expectedSource{{{1, 0.75}, {2, 0.25}}, 3, {first, 0, 0}};
        const TransferAmount expectedRecipient{{{1, 0.25}, {2, 1.75}}, 14, {first + second, 0, 0}};
        requireSimulationCondition(
            failures,
            result.stocks[0].amount == expectedSource && result.stocks[1].amount == expectedRecipient &&
                result.balance.before == result.balance.after,
            "Relative speed 4 m/s yields the same 4 J of mixing energy under a shared translation");
        const auto moved = stocks[0].amount;
        std::array outgoing{TransferRequest{2, position, 1, 2, moved}};
        const auto emptied = resolveTransfers(stocks, outgoing).value();
        requireSimulationCondition(failures,
                                   emptied.stocks[0].amount.internalEnergyJoules == 0 &&
                                       emptied.stocks[0].amount.momentumKilogramMetersPerSecond ==
                                           world::Vector3Double{} &&
                                       emptied.balance.before.components == emptied.balance.after.components &&
                                       emptied.balance.before.momentumKilogramMetersPerSecond ==
                                           emptied.balance.after.momentumKilogramMetersPerSecond,
                                   "Empty stock retains neither kinetic nor internal energy");
        // Reduced mass 2/3 kg times (4 m/s)^2 / 2 gives 16/3 J of mixing energy on top of 13 J.
        // Four epsilons cover the division by three, kinetic products and final binary64 energy.
        constexpr double tolerance = 4 * std::numeric_limits<double>::epsilon();
        requireSimulationNear(failures, "Full withdrawal into 1 kg, relative speed 4 m/s",
                              emptied.stocks[1].amount.internalEnergyJoules, 55.0 / 3, tolerance * 55 / 3, "J");
        requireSimulationNear(failures, "Full withdrawal, planet-frame total energy",
                              emptied.balance.after.totalEnergyJoules, emptied.balance.before.totalEnergyJoules,
                              tolerance * emptied.balance.before.totalEnergyJoules, "J");
        outgoing[0].amount.internalEnergyJoules -= 1;
        const auto stranded = resolveTransfers(stocks, outgoing);
        requireSimulationCondition(failures, !stranded && stranded.error().contains("empty stock"),
                                   "Leaving 1 J after the final kilogram is rejected in every frame");
    }
}

void checkSlowMixing(int& failures, const interval::IntervalPosition& position) {
    // At 1 J, mixing 1 kg at rest and 1 kg moving at 1e-9 m/s adds only 2.5e-19 J.
    // The energy change rounds away but the added momentum and mass remain observable.
    for (const double initial : {0.0, 1.0}) {
        const std::array stocks{TransferStock{1, {{{1, 1}}, initial}}, TransferStock{2, {{{1, 1}}, 0, {1e-9, 0, 0}}}};
        const std::array requests{TransferRequest{1, position, 2, 1, stocks[1].amount}};
        const auto result = resolveTransfers(stocks, requests);
        requireSimulationCondition(failures, result.has_value(),
                                   result ? "Slow mixing accepted" : result.error().c_str());
        if (result) {
            const auto& amount = result->stocks[0].amount;
            requireSimulationCondition(failures,
                                       amount.momentumKilogramMetersPerSecond.coordinateX == 1e-9 &&
                                           amount.components == std::vector<world::ComponentMass>{{1, 2}},
                                       "Slow mixing adds 1 kg and 1e-9 kg m/s");
            const double expected = initial + 2.5e-19;
            requireSimulationNear(failures, "Slow mixing with relative speed 1e-9 m/s", amount.internalEnergyJoules,
                                  expected, 2 * std::numeric_limits<double>::epsilon() * 2.5e-19, "J");
        }
    }
    // A one-spacing relative velocity at 1 m/s releases a representable amount at zero internal energy.
    const double spacing = std::numeric_limits<double>::epsilon();
    const std::array stocks{TransferStock{1, {{{1, 1}}, 0, {1, 0, 0}}},
                            TransferStock{2, {{{1, 1}}, 0, {1 + spacing, 0, 0}}}};
    const auto result =
        resolveTransfers(stocks, std::array{TransferRequest{1, position, 2, 1, stocks[1].amount}}).value();
    requireSimulationNear(failures, "Neighbouring velocities at 1 m/s", result.stocks[0].amount.internalEnergyJoules,
                          spacing * spacing / 4, std::numeric_limits<double>::denorm_min(), "J");
}

void checkRoundedVelocity(int& failures, const interval::IntervalPosition& position) {
    const MinimumInternalEnergy minimum = [](std::uint64_t, auto) {
        return 0.;
    };
    for (const double initial : {0.0, 1.0}) {
        const std::array stocks{TransferStock{1, {{{1, 12}}, initial, {4, 0, 0}}}, TransferStock{2, {}}};
        const std::array requests{TransferRequest{1, position, 1, 2, {{{1, 7}}, 0, {7.0 / 3, 0, 0}}}};
        const auto result = resolveTransfers(stocks, requests, {}, minimum);
        requireSimulationCondition(failures,
                                   result && result->stocks[0].amount.internalEnergyJoules == initial &&
                                       result->stocks[1].amount.internalEnergyJoules == 0 &&
                                       result->stocks[1].amount.momentumKilogramMetersPerSecond.coordinateX == 7.0 / 3,
                                   result ? "7 kg at the source speed of 1/3 m/s has no relative energy"
                                          : result.error().c_str());
    }
}

void checkUnequalMasses(int& failures, const interval::IntervalPosition& position) {
    constexpr double heavy = 0x1p54;
    const auto later = interval::bindPosition(position.interval, {4, 5}).value();
    const std::array stocks{TransferStock{1, {{{1, heavy}}, 0, {heavy, 0, 0}}}, TransferStock{2, {{{2, 1}}, 0}},
                            TransferStock{3, {}}};
    const std::array intoLight{TransferRequest{1, position, 1, 2, stocks[0].amount},
                               TransferRequest{2, later, 2, externalArea, {{}, 0.25}}};
    const auto occupied = resolveTransfers(stocks, intoLight);
    requireSimulationCondition(failures,
                               occupied && occupied->stocks[1].amount.internalEnergyJoules == 0.25 &&
                                   occupied->balance.outgoing.totalEnergyJoules == 0.25,
                               "Mixing into an existing 1 kg also makes 0.5 J available before the 0.25 J withdrawal");
    for (const bool heavyFirst : {true, false}) {
        std::vector requests{TransferRequest{heavyFirst ? 1U : 2U, position, 1, 3, stocks[0].amount},
                             TransferRequest{heavyFirst ? 2U : 1U, position, 2, 3, stocks[1].amount}};
        const auto mixed = resolveTransfers(stocks, requests).value();
        // 0.5 * 2^54/(2^54 + 1) J rounds to 0.5 J. The separate keys preserve both masses.
        const auto& amount = mixed.stocks[2].amount;
        requireSimulationCondition(failures,
                                   amount.components == std::vector<world::ComponentMass>{{1, heavy}, {2, 1}} &&
                                       amount.momentumKilogramMetersPerSecond.coordinateX == heavy,
                                   "2^54 kg and 1 kg arrive together with their individual components intact");
        requireSimulationNear(failures, heavyFirst ? "Heavy identity first" : "Light identity first",
                              amount.internalEnergyJoules, 0.5, std::numeric_limits<double>::denorm_min(), "J");
        requests.push_back({3, later, 3, externalArea, {{}, 0.25}});
        const auto spent = resolveTransfers(stocks, requests);
        requireSimulationCondition(failures,
                                   spent && spent->stocks[2].amount.internalEnergyJoules == 0.25 &&
                                       spent->balance.outgoing.totalEnergyJoules == 0.25,
                                   "Withdrawing 0.25 J at 4/5 succeeds under either assignment of transfer identities");
    }
}

void checkWithdrawalPolicy(int& failures, const interval::IntervalPosition& position) {
    const std::array stocks{TransferStock{1, {{{1, 2}}, 10}}, TransferStock{2, {{{1, 1}}, 5}}};
    for (const auto source : {std::uint64_t{1}, externalArea}) {
        std::vector<std::uint64_t> checked;
        const MinimumInternalEnergy minimum = [&](std::uint64_t area, auto) {
            checked.push_back(area);
            return 0.;
        };
        const std::array requests{TransferRequest{1, position, source, 2, {{{1, 1}}, -10}}};
        const auto result = resolveTransfers(stocks, requests, {}, minimum);
        const auto expected = source == externalArea ? std::vector<std::uint64_t>{} : std::vector<std::uint64_t>{1};
        requireSimulationCondition(failures,
                                   result && result->stocks[1].amount.internalEnergyJoules == -5 && checked == expected,
                                   "Only internal sources use the withdrawal floor, a signed inflow may leave -5 J");
    }
}
} // namespace

int checkTransferFrames() {
    int failures = 0;
    const auto position = interval::bindPosition(interval::rootInterval(1), {1, 2}).value();
    checkMixtureReference(failures, position);
    checkRelativeMotion(failures, position);
    checkEnergyBound(failures, position);
    checkSlowMixing(failures, position);
    checkRoundedVelocity(failures, position);
    checkWithdrawalPolicy(failures, position);
    checkUnequalMasses(failures, position);
    return failures;
}
} // namespace derivean::simulation::test
