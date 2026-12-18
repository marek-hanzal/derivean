#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"
#include <algorithm>
#include <array>
#include <limits>

namespace derivean::simulation::test {
namespace {
using namespace transfer;

TransferAmount moving(double kilograms) {
    return {{{7, kilograms}}, 10 * kilograms, {2 * kilograms, 0, 0}};
}

// #467's control law shares any shortage equally between the unsatisfied claims.
std::expected<std::vector<double>, std::string> allocate(std::span<const TransferStock> stocks,
                                                         std::span<const TransferRequest> requests) {
    const auto source = std::ranges::find(stocks, requests.front().source, &TransferStock::area);
    const auto available = source->amount.components.at(0).kilograms;
    double requested = 0;
    for (const auto& request : requests) {
        requested += request.amount.components.at(0).kilograms;
    }
    const auto reduction = std::max(0.0, requested - available) / static_cast<double>(requests.size());
    std::vector<double> fractions;
    for (const auto& request : requests) {
        const auto kilograms = request.amount.components.at(0).kilograms;
        fractions.push_back((kilograms - reduction) / kilograms);
    }
    return fractions;
}

void checkStock(int& failures, const TransferStock& stock, std::uint64_t area, double kilograms) {
    requireSimulationCondition(failures, stock.area == area, "Area identity survives depletion");
    const auto& amount = stock.amount;
    const auto& component = amount.components.at(0);
    requireSimulationCondition(failures, component.component == 7, "Transferred component retains its key");
    // All integer expectations are exactly representable. A strict one-spacing bound admits only exact results here.
    constexpr auto exact = std::numeric_limits<double>::denorm_min();
    requireSimulationNear(failures, "stock after allocation", component.kilograms, kilograms, exact, "kg");
    requireSimulationNear(failures, "carried internal energy", amount.internalEnergyJoules, kilograms * 10, exact, "J");
    requireSimulationNear(failures, "carried X momentum", amount.momentumKilogramMetersPerSecond.coordinateX,
                          kilograms * 2, exact, "kg m/s");
}

void checkTiming(int& failures) {
    const auto root = interval::rootInterval(1);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    const auto secondHalf = interval::intervalPart(root, 1, 2).value();
    const std::array stocks{TransferStock{13, moving(600)}, TransferStock{21, {}}, TransferStock{37, {}}};
    for (const bool simultaneous : {true, false}) {
        const auto early = interval::bindPosition(firstHalf, simultaneous ? interval::LocalCoordinate{1, 1}
                                                                          : interval::LocalCoordinate{2, 5})
                               .value();
        const auto late = interval::bindPosition(secondHalf, simultaneous ? interval::LocalCoordinate{0, 1}
                                                                          : interval::LocalCoordinate{3, 5})
                              .value();
        std::array requests{TransferRequest{9, early, 13, 21, moving(400)},
                            TransferRequest{4, late, 13, 37, moving(300)}};
        for (int order = 0; order < 2; ++order) {
            std::ranges::reverse(requests);
            auto result = resolveTransfers(stocks, requests, allocate);
            requireSimulationCondition(failures, result.has_value(),
                                       result ? "Withdrawal accepted" : result.error().c_str());
            if (!result) {
                continue;
            }
            checkStock(failures, result->stocks.at(0), 13, 0);
            checkStock(failures, result->stocks.at(1), 21, simultaneous ? 350 : 400);
            checkStock(failures, result->stocks.at(2), 37, simultaneous ? 250 : 200);
            const auto& balance = result->balance;
            requireSimulationCondition(failures,
                                       balance.before == balance.after && balance.after.totalEnergyJoules == 7200 &&
                                           balance.after.momentumKilogramMetersPerSecond ==
                                               core::Vector3Double{1200, 0, 0},
                                       "Moving control conserves 7200 J and (1200, 0, 0) kg m/s");
            const auto& first = result->approved.at(0);
            requireSimulationCondition(failures,
                                       result->approved.size() == 2 && first.identity == (simultaneous ? 4 : 9) &&
                                           first.source == 13 && first.recipient == (simultaneous ? 37 : 21) &&
                                           first.amount == result->stocks.at(simultaneous ? 2 : 1).amount &&
                                           first.position.interval == (simultaneous ? secondHalf : firstHalf),
                                       "Approved parcel keeps its identity, position and both endpoints");
        }
    }
    requireSimulationCondition(failures, stocks[0].amount == moving(600), "Trials leave the input unchanged");
}

void checkCommonMotion(int& failures) {
    const auto position = interval::bindPosition(interval::rootInterval(3), {1, 2}).value();
    for (const double speed : {2.0, 3.0, 100.0, 10000.0}) {
        const auto movingStock = [speed](double kilograms) {
            return TransferAmount{{{4, kilograms}}, 0, {speed * kilograms, 0, 0}};
        };
        const std::array stocks{TransferStock{1, movingStock(1)}, TransferStock{2, movingStock(1)}};
        for (const double kilograms : {0.059, 0.002, 0.007, 0.035}) {
            const std::array requests{TransferRequest{1, position, 1, 2, movingStock(kilograms)}};
            const auto result = resolveTransfers(stocks, requests);
            const auto inputs = "Transfer " + std::to_string(kilograms) + " kg at shared speed " +
                                std::to_string(speed) + " m/s, expected zero internal energy change in J";
            requireSimulationCondition(failures,
                                       result && result->stocks[0].amount.internalEnergyJoules == 0 &&
                                           result->stocks[1].amount.internalEnergyJoules == 0,
                                       inputs.c_str());
        }
    }
}

void checkEnergy(int& failures) {
    const auto position = interval::bindPosition(interval::rootInterval(2), {1, 2}).value();
    const std::array stocks{TransferStock{2, {{{9, 1}}, 0}}, TransferStock{5, {{{9, 1}}, 100}},
                            TransferStock{8, {{{9, 1}}, 0}}};
    std::array requests{TransferRequest{1, position, 5, 2, {{}, 25}}, TransferRequest{2, position, 5, 8, {{}, 25}}};
    const auto result = resolveTransfers(stocks, requests).value();
    std::ranges::reverse(requests);
    const auto reversed = resolveTransfers(stocks, requests).value();
    requireSimulationCondition(failures,
                               result.stocks == reversed.stocks && result.stocks[0].amount.internalEnergyJoules == 25 &&
                                   result.stocks[1].amount.internalEnergyJoules == 50 &&
                                   result.stocks[2].amount.internalEnergyJoules == 25,
                               "Simultaneous energy-only debits produce (25, 50, 25) J in either delivery order");

    const auto end = interval::bindPosition(position.interval, {1, 1}).value();
    const std::array successive{TransferRequest{1, position, 5, 2, {{}, 4}}, TransferRequest{2, end, 5, 2, {{}, 1}}};
    const auto received = resolveTransfers(stocks, successive).value();
    requireSimulationCondition(
        failures,
        received.approved.size() == 2 && received.approved[0].position.coordinate == position.coordinate &&
            received.approved[1].position.coordinate == end.coordinate &&
            received.approved[0].amount.internalEnergyJoules == 4 &&
            received.approved[1].amount.internalEnergyJoules == 1 &&
            received.stocks[0].amount.internalEnergyJoules == 5 &&
            received.stocks[1].amount.internalEnergyJoules == 95 && stocks[1].amount.internalEnergyJoules == 100,
        "Two arrivals deliver 4 J at the midpoint and 1 J at the end without changing inputs");

    // Opposite unit masses at velocities (1, -2, 2) and (-1, 2, -2) m/s each carry 4.5 J.
    const std::array streams{TransferStock{7, {{{4, 0.75}, {1, 0.25}}, 12, {1, -2, 2}}},
                             TransferStock{8, {{{1, 1}}, 3, {-1, 2, -2}}}};
    const std::array mixture{TransferRequest{3, position, 7, 8, streams.front().amount}};
    const auto mixed = resolveTransfers(streams, mixture).value();
    const TransferAmount expected{{{1, 1.25}, {4, 0.75}}, 24, {}};
    requireSimulationCondition(failures,
                               mixed.stocks.back().amount == expected && mixed.balance.before == mixed.balance.after,
                               "Mixture gains 9 J of internal energy as all three momentum components cancel");
    const std::array outside{TransferRequest{1, position, externalArea, 8, streams.front().amount},
                             TransferRequest{2, position, 7, externalArea, {{}, 2}}};
    const auto open = resolveTransfers(streams, outside).value();
    const auto& balance = open.balance;
    requireSimulationCondition(failures,
                               balance.incoming.totalEnergyJoules == 16.5 && balance.outgoing.totalEnergyJoules == 2 &&
                                   balance.before.totalEnergyJoules == 24 && balance.after.totalEnergyJoules == 38.5 &&
                                   balance.after.momentumKilogramMetersPerSecond == core::Vector3Double{1, -2, 2} &&
                                   balance.incoming.components ==
                                       std::vector<world::ComponentMass>{{1, 0.25}, {4, 0.75}},
                               "External input carries 1 kg, 16.5 J and (1, -2, 2) kg m/s, output carries 2 J");
}
} // namespace

int checkTransferFrames();
int checkTransferOverlap();
int checkTransferRejections();

int runPhysicalTransferTests() {
    int failures = checkTransferFrames();
    failures += checkTransferOverlap();
    failures += checkTransferRejections();
    checkTiming(failures);
    checkEnergy(failures);
    checkCommonMotion(failures);
    return failures;
}
} // namespace derivean::simulation::test
