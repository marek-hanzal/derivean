#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"
#include <array>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace transfer;

void checkMixing(int& failures, const interval::IntervalPosition& position, double heavy, double withdrawn) {
    const auto later = interval::bindPosition(position.interval, {4, 5}).value();
    const std::array stocks{TransferStock{1, {{{1, heavy}}, 0, {heavy, 0, 0}}}, TransferStock{2, {{{2, 2}}, 0}},
                            TransferStock{3, {}}};
    // At 1 m/s relative speed, half the reduced mass gives the released joules. The scaled
    // denominator avoids losing the small mass before division. Nonzero remainders are powers of two.
    const double rest = 2 - withdrawn;
    const double expected = 0.5 * rest / (1 + rest / heavy);
    const auto label = std::to_string(heavy) + " kg entering while " + std::to_string(withdrawn) + " kg leave 2 kg";
    for (const bool exchangeIdentities : {false, true}) {
        std::vector requests{TransferRequest{1, position, 1, 2, stocks[0].amount},
                             TransferRequest{2, position, 2, 3, {{{2, withdrawn}}, 0}}};
        if (exchangeIdentities) {
            std::swap(requests.front().identity, requests.back().identity);
        }
        const auto mixed = resolveTransfers(stocks, requests);
        requireSimulationCondition(
            failures,
            mixed && mixed->stocks[1].amount.components == std::vector<world::ComponentMass>{{1, heavy}, {2, rest}} &&
                mixed->stocks[2].amount.components == std::vector<world::ComponentMass>{{2, withdrawn}} &&
                mixed->stocks[1].amount.momentumKilogramMetersPerSecond.coordinateX == heavy,
            mixed ? label.c_str() : mixed.error().c_str());
        if (mixed) {
            // Powers of two make the frame products and the reduced-mass result exact after rounding.
            requireSimulationNear(failures, label.c_str(), mixed->stocks[1].amount.internalEnergyJoules, expected,
                                  std::numeric_limits<double>::denorm_min(), "J");
        }
        requests.push_back({3, position, 2, externalArea, {{}, 0.25}});
        const auto simultaneous = resolveTransfers(stocks, requests);
        requireSimulationCondition(
            failures, !simultaneous && simultaneous.error().contains(rest == 0 ? "empty stock" : "overdrawn"),
            "The arriving parcel cannot fund a simultaneous debit of 0.25 J");
        requests.back().position = later;
        const auto spent = resolveTransfers(stocks, requests);
        requireSimulationCondition(failures,
                                   expected >= 0.25
                                       ? spent && spent->stocks[1].amount.internalEnergyJoules == expected - 0.25 &&
                                             spent->balance.outgoing.totalEnergyJoules == 0.25
                                       : !spent && spent.error().contains("overdrawn"),
                                   (label + ", available for a later 0.25 J withdrawal").c_str());
    }
}

void checkMovingRemainder(int& failures, const interval::IntervalPosition& position) {
    // At rest with 1 J, the stock sends 1 kg at -1 m/s. The remaining kilogram moves at
    // +1 m/s with no internal energy. Mixing it with 1 kg at -1 m/s releases exactly 1 J.
    const std::array stocks{TransferStock{1, {{{1, 2}}, 1}}, TransferStock{2, {{{2, 1}}, 0, {-1, 0, 0}}}};
    const std::array requests{TransferRequest{1, position, 1, externalArea, {{{1, 2}}, 0, {-2, 0, 0}}},
                              TransferRequest{2, position, 2, 1, stocks[1].amount}};
    int allocations = 0;
    const auto mixed = resolveTransfers(stocks, requests, [&](auto original, auto simultaneous) {
        ++allocations;
        requireSimulationCondition(failures,
                                   original.front().amount == stocks.front().amount && simultaneous.size() == 2,
                                   "Allocate both requests together against the original 2 kg stock");
        return std::vector<double>{0.5, 1};
    });
    const TransferAmount expected{{{1, 1}, {2, 1}}, 1};
    requireSimulationCondition(failures,
                               allocations == 1 && mixed && mixed->stocks.front().amount == expected &&
                                   mixed->balance.outgoing.totalEnergyJoules == 0.5,
                               "Opposite momenta of the remainder and arrival release 1 J after exporting 0.5 J");
}

void checkSingleRounding(int& failures, const interval::IntervalPosition& position) {
    // At this magnitude rounding the intermediate (2^54 - 5) J before adding 3 J
    // would restore 2^54 J and erase a representable net debit of 2 J.
    const std::array stocks{TransferStock{1, {{{1, 1}}, 0x1p54}}};
    const std::array requests{TransferRequest{1, position, 1, externalArea, {{}, 5}},
                              TransferRequest{2, position, externalArea, 1, {{}, 3}}};
    const auto mixed = resolveTransfers(stocks, requests);
    requireSimulationCondition(failures, mixed && mixed->stocks.front().amount.internalEnergyJoules == 0x1p54 - 2,
                               "Simultaneous 5 J out and 3 J in preserve a net debit of 2 J");
}
} // namespace

int checkTransferOverlap() {
    int failures = 0;
    const auto position = interval::bindPosition(interval::rootInterval(1), {1, 2}).value();
    for (const double heavy : {0x1p30, 0x1p54}) {
        for (const double withdrawn : {1.0, 1.5, 2.0}) {
            checkMixing(failures, position, heavy, withdrawn);
        }
    }
    checkMovingRemainder(failures, position);
    checkSingleRounding(failures, position);
    return failures;
}
} // namespace derivean::simulation::test
