#include "SimulationTestSupport.hpp"
#include "initial-mixing-exchange/fn/Exchange.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {
using namespace initialMixing;

std::vector<Allocation> settle(std::span<const Inventory> inventories, std::span<const Request> requests) {
    auto result = initialMixing::exchange(inventories, requests);
    if (!result || result->size() != inventories.size()) {
        throw std::runtime_error(result ? "Exchange changed the point count" : result.error());
    }
    return std::move(*result);
}

void checkExact(int& failures, const std::string& inputs, Allocation actual, Allocation expected) {
    const auto check = [&](double value, double target, const char* quantity) {
        requireSimulationCondition(
            failures, std::bit_cast<std::uint64_t>(value) == std::bit_cast<std::uint64_t>(target),
            std::format("{} | {} expected {} exactly, got {}", inputs, quantity, target, value).c_str());
    };
    check(actual.ironKilograms, expected.ironKilograms, "Fe kg");
    check(actual.silicateKilograms, expected.silicateKilograms, "silicate kg");
    check(actual.internalEnergyJoules, expected.internalEnergyJoules, "J");
}

void checkTenKilograms(int& failures) {
    Inventory inventories[]{{300, 700, 1760e6, 1.2e6, 2e6}, {600, 1400, 3520e6, 1.2e6, 2e6}};
    for (std::size_t first : {0U, 1U}) {
        const auto second = 1 - first;
        const Request requests[]{{first, second, 10}};
        const auto result = settle(inventories, requests);
        const auto& lighter = result[first];
        const auto& heavier = result[second];
        checkExact(failures, "10 kg from 1000 kg", lighter, {290, 710, 1768e6});
        checkExact(failures, "10 kg from 2000 kg", heavier, {610, 1390, 3512e6});
        checkExact(failures, "10 kg joint totals",
                   {lighter.ironKilograms + heavier.ironKilograms,
                    lighter.silicateKilograms + heavier.silicateKilograms,
                    lighter.internalEnergyJoules + heavier.internalEnergyJoules},
                   {900, 2100, 5280e6});
        for (const auto& [point, expected] : {std::pair{lighter, 29.0}, std::pair{heavier, 30.5}}) {
            requireSimulationNear(failures, "10 kg, iron fraction",
                                  100 * point.ironKilograms / (point.ironKilograms + point.silicateKilograms), expected,
                                  std::numeric_limits<double>::denorm_min(), "%");
        }
        std::swap(inventories[0], inventories[1]);
    }
}

void checkOverlap(int& failures) {
    constexpr Inventory inventories[]{{6, 4, 48, 2, 9}, {10, 3, 24, 3, -2}, {2, 4, 18, -5, 7}, {0, 12, 132, 0, 11}};
    // The Fe quotas at 0 and 2 are 1/2 and 1/4. The silicate quotas at 1 and 2 are 1/4 and 4/7.
    // Accepted kilograms in the order below are 1, 1.5, 2.5, 2, 4. All energies use the original stocks.
    constexpr Request requests[]{{0, 1, 4}, {0, 3, 3}, {0, 3, 5}, {2, 1, 8}, {1, 2, 7}};
    constexpr Allocation expected[]{{1, 9, 80}, {9, 4, 38}, {4, 2, 8}, {4, 8, 96}};
    std::array<std::size_t, 5> order{0, 1, 2, 3, 4};
    do {
        std::array<Request, order.size()> permutation;
        std::ranges::transform(order, permutation.begin(), [&](std::size_t index) {
            return requests[index];
        });
        const auto result = settle(inventories, permutation);
        for (std::size_t point = 0; point < result.size(); ++point) {
            const auto description =
                std::format("Claims {}{}{}{}{} at point {}", order[0], order[1], order[2], order[3], order[4], point);
            checkExact(failures, description, result[point], expected[point]);
        }
    } while (std::ranges::next_permutation(order).found);
}

void checkEmptyStocks(int& failures) {
    constexpr Inventory inventories[]{{4, 0, -0.0, 0, 0}, {0, 4, 8, 0, 2}, {0, 3, 9, 0, 3}};
    constexpr Request inactive[]{{1, 0, 4}, {1, 2, 3}, {0, 1, 0}};
    for (const auto requests : {std::span<const Request>{}, std::span<const Request>{inactive}}) {
        const auto unchanged = settle(inventories, requests);
        for (std::size_t point = 0; point < unchanged.size(); ++point) {
            const auto& source = inventories[point];
            checkExact(failures, "Zero effective request", unchanged[point],
                       {source.ironKilograms, source.silicateKilograms, source.internalEnergyJoules});
        }
    }
    constexpr Request simultaneous[]{{0, 1, 4}, {1, 2, 3}, {1, 0, 4}};
    const auto result = settle(inventories, simultaneous);
    checkExact(failures, "Full withdrawal of 4 kg", result[0], {0, 4, 8});
    checkExact(failures, "Incoming 4 kg cannot be spent", result[1], {4, 0, 0});
    checkExact(failures, "Unfunded second request", result[2], {0, 3, 9});
}

void checkRange(int& failures) {
    constexpr double largest = std::numeric_limits<double>::max();
    constexpr double smallest = std::numeric_limits<double>::denorm_min();
    constexpr Inventory inventories[]{{1, 0, 0, 0, 0}, {0, 1, 3, 0, 3}, {0, 1, 6, 0, 6}, {0, 1, 9, 0, 9}};
    constexpr Request thirds[]{{0, 1, largest}, {0, 2, largest}, {0, 3, largest}};
    const auto result = settle(inventories, thirds);
    checkExact(failures, "Demand overflows binary64, all 1 kg shared", result[0], {0, 1, 6});
    for (std::size_t point = 1; point < result.size(); ++point) {
        checkExact(failures, "1/3 kg each", result[point], {1.0 / 3, 2.0 / 3, 2.0 * point});
    }
    constexpr Inventory extreme[]{{smallest, 0, smallest, 1, 0}, {0, smallest, -smallest, 0, -1}};
    constexpr Request full[]{{0, 1, largest}};
    const auto tiny = settle(extreme, full);
    checkExact(failures, "Smallest Fe stock", tiny[0], {0, smallest, -smallest});
    checkExact(failures, "Smallest silicate stock", tiny[1], {smallest, 0, smallest});
    constexpr Inventory opposite[]{{1, 0, largest, largest, 0}, {0, 1, -largest, 0, -largest}};
    const auto signedEnergy = settle(opposite, full);
    checkExact(failures, "Opposite extreme energies", signedEnergy[0], {0, 1, -largest});
    checkExact(failures, "Opposite extreme energies", signedEnergy[1], {1, 0, largest});
}

void checkRoundingBoundaries(int& failures) {
    constexpr double spacing = std::numeric_limits<double>::epsilon();
    const auto reject = [&](double iron, double silicate, double kilograms) {
        for (std::size_t source : {0U, 1U}) {
            Inventory inventories[]{{iron, silicate, 0, 0, 0}, {0, kilograms, 0, 0, 0}};
            if (source == 1) {
                std::swap(inventories[0].ironKilograms, inventories[0].silicateKilograms);
                std::swap(inventories[1].ironKilograms, inventories[1].silicateKilograms);
            }
            const Request requests[]{{source, 1 - source, kilograms}};
            const auto result = initialMixing::exchange(inventories, requests);
            const auto outcome = result ? std::format("returned {} kg Fe, {} kg silicate", result->at(0).ironKilograms,
                                                      result->at(0).silicateKilograms)
                                        : result.error();
            requireSimulationCondition(
                failures, !result && result.error().contains("Point 0 cannot represent Fe change"),
                std::format("Point 0, {} kg Fe and {} kg silicate, {} kg from {} | expected rejection, {}",
                            inventories[0].ironKilograms, inventories[0].silicateKilograms, kilograms, source, outcome)
                    .c_str());
        }
    };
    reject(0.625 * spacing, 1, 0.25 * spacing);
    reject(1, 1 + spacing, 0.5 * spacing);

    constexpr Inventory unequal[]{{1.e17, 1.e17, 0, 0, 0}, {1.e22, 1.e22, 0, 0, 0}};
    constexpr Request lost[]{{0, 1, 32}};
    const auto failed = initialMixing::exchange(unequal, lost);
    requireSimulationCondition(failures, !failed && failed.error().contains("Point 1"),
                               "32 kg changes the smaller 1e17 kg stocks but vanishes at 1e22 kg");
    constexpr double amount = 0x1p23;
    constexpr Request visible[]{{0, 1, amount}};
    const auto exchanged = settle(unequal, visible);
    checkExact(failures, "2^23 kg at 1e17 kg", exchanged[0], {1.e17 - amount, 1.e17 + amount, 0});
    checkExact(failures, "2^23 kg at 1e22 kg", exchanged[1], {1.e22 + amount, 1.e22 - amount, 0});
}

void checkFailures(int& failures) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double undefined = std::numeric_limits<double>::quiet_NaN();
    Inventory inventories[]{{2, 1, 5, 1, 3}, {1, 2, 5, 1, 2}};
    const auto reject = [&](Request request, const char* reason) {
        const auto result = initialMixing::exchange(inventories, std::span{&request, 1});
        requireSimulationCondition(failures, !result && result.error().contains(reason),
                                   std::format("{} kg from {} to {} | expected {}, got {}", request.kilograms,
                                               request.ironSource, request.silicateSource, reason,
                                               result ? "accepted" : result.error())
                                       .c_str());
    };
    for (const Request request : {Request{0, 0, 1}, Request{2, 1, 1}, Request{0, 2, 1}, Request{0, 1, -1},
                                  Request{0, 1, infinity}, Request{0, 1, undefined}}) {
        reject(request, "Invalid exchange");
    }
    reject({0, 1, 0x1p-60}, "Point 0 cannot represent Fe change");
    for (const Inventory invalid :
         {Inventory{-1, 2, 0, 0, 0}, Inventory{0, 0, 0, 0, 0}, Inventory{1, 1, undefined, 0, 0},
          Inventory{1, 1, 0, infinity, 0}, Inventory{1, undefined, 0, 0, 0}}) {
        inventories[1] = invalid;
        reject({0, 1, 1}, "Invalid point 1");
    }
    inventories[1] = {1, 2, 0x1p60, 1, 2};
    reject({0, 1, 1}, "Point 1 cannot represent energy change");
    inventories[1] = {1, 2, 0, 1, std::numeric_limits<double>::max()};
    reject({0, 1, 2}, "Point 0 cannot represent energy change");
}
} // namespace

int runMixingExchangeTests() {
    int failures = 0;
    checkTenKilograms(failures);
    checkOverlap(failures);
    checkEmptyStocks(failures);
    checkRange(failures);
    checkRoundingBoundaries(failures);
    checkFailures(failures);
    return failures;
}
} // namespace derivean::simulation::test
