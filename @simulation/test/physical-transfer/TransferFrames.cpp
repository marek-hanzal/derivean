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
} // namespace

int checkTransferFrames() {
    int failures = 0;
    const auto position = interval::bindPosition(interval::rootInterval(1), {1, 2}).value();
    checkMixtureReference(failures, position);
    checkRelativeMotion(failures, position);
    checkEnergyBound(failures, position);
    return failures;
}
} // namespace derivean::simulation::test
