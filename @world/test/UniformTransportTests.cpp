#include "SimulationTestSupport.hpp"
#include "world-balance/fn/Encoding.hpp"
#include "world-flux/fn/UniformTransport.hpp"

#include <array>
#include <limits>
#include <string>

namespace derivean::simulation::test {
namespace {

using namespace world;
using Balances = std::vector<MaterialBalance>;
constexpr auto maximum = std::numeric_limits<QuantityCount>::max();
constexpr auto minimum = std::numeric_limits<QuantityCount>::min();

void expectBalances(int& failures, const char* description, const Balances& actual, const Balances& expected) {
    auto details = std::string(description);
    if (actual.size() != expected.size()) {
        details += " | expected size " + std::to_string(expected.size()) + ", actual " + std::to_string(actual.size());
    } else {
        for (std::size_t index = 0; index < expected.size(); ++index) {
            if (actual[index] != expected[index]) {
                details += " | index " + std::to_string(index) + " counts (hex) expected " +
                           encodeBalance(expected[index]) + ", actual " + encodeBalance(actual[index]);
                break;
            }
        }
    }
    requireSimulationCondition(failures, actual == expected, details.c_str());
}

void checkWithdrawals(int& failures) {
    const Balances opening{{5, -7, {1, 2, -3}}, {4, 2, {6, -2, -6}}, {7, -35, {14, 0, 7}}, {3, 12, {0, -6, 9}}, {1, 1}};
    constexpr StockEdge edges[]{{0, 1}, {1, 3}, {1, 2}, {1, 4}, {0, 2}, {0, 3}};
    constexpr QuantityCount masses[]{-1, -2, 1, 2, 0, 1};
    Balances result, transfers;
    requireSimulationCondition(failures, transportUniformStocks(edges, masses, opening, result, &transfers),
                               "Donor 1 sends 1, 1, 2 of 4 counts despite an intervening arrival");
    // Its energy prefixes are 0.5, 1 and 2. Momentum X prefixes are 1.5, 3 and 6.
    expectBalances(
        failures, "Signed edge differences round the two half counts to even", transfers,
        {{-1, 0, {-2, 0, 2}}, {-2, -8, {0, 4, -6}}, {1, 1, {1, -1, -1}}, {2, 1, {3, -1, -3}}, {}, {1, -1, {0, 0, -1}}});
    expectBalances(
        failures, "Closing balances retain every count from the five opening channels", result,
        {{5, -6, {3, 2, -4}}, {2, 8, {0, -4, 6}}, {8, -34, {15, -1, 6}}, {2, 3, {0, -2, 2}}, {3, 2, {3, -1, -3}}});

    auto inPlace = opening;
    requireSimulationCondition(failures, transportUniformStocks(edges, masses, inPlace, inPlace),
                               "An unrecorded batch can replace the opening vector");
    expectBalances(failures, "Recording does not change settlement", inPlace, result);
    constexpr std::array<QuantityCount, std::size(edges)> zero{};
    requireSimulationCondition(failures, transportUniformStocks(edges, zero, opening, result, &transfers),
                               "Zero flux commits the original state");
    expectBalances(failures, "Zero flux preserves all signed counts", result, opening);
    expectBalances(failures, "Zero flux clears stale transfers", transfers, Balances(std::size(edges)));
}

void checkManyOutlets(int& failures) {
    Balances opening(10);
    opening.front() = {9, 4, {0, -9, 18}};
    std::vector<StockEdge> edges;
    Balances expected(10);
    for (std::uint32_t receiver = 1; receiver <= 9; ++receiver) {
        edges.push_back({0, receiver});
        // Four energy counts split among nine unit withdrawals go to every second outlet.
        expected[receiver] = {1, receiver % 2 == 0 ? 1 : 0, {0, -1, 2}};
    }
    Balances result;
    requireSimulationCondition(failures,
                               transportUniformStocks(edges, std::vector<QuantityCount>(9, 1), opening, result),
                               "Nine outgoing edges can exhaust one stock without a fixed face limit");
    expectBalances(failures, "The empty donor retains nothing and all nine receipts sum to the opening", result,
                   expected);
}

void checkWideCounts(int& failures) {
    constexpr QuantityCount unit = UnsignedCount{1} << 115U;
    constexpr QuantityCount half = unit / 2;
    const Balances opening{{unit + 3, -2 * unit + 7, {unit + 5, unit - 17, -unit + 1}}, {3, 1}, {1, -1}};
    constexpr StockEdge edges[]{{0, 2}, {0, 1}};
    constexpr QuantityCount masses[]{half, half};
    Balances result, transfers;
    requireSimulationCondition(failures, transportUniformStocks(edges, masses, opening, result, &transfers),
                               "Two withdrawals of 2^114 from 2^115 + 3 counts");
    // Reference from Python round(Fraction(quantity * prefix, openingMass)) with unbounded integers.
    constexpr std::array<QuantityCount, 3> momentum{half + 1, half - 10, -half + 2};
    expectBalances(failures, "The second allocation carries the indivisible energy count", transfers,
                   {{half, -unit + 6, momentum}, {half, -unit + 7, momentum}});
    expectBalances(failures, "A three-count residual survives products wider than 128 bits", result,
                   {{3, -6, {3, 3, -3}}, {half + 3, -unit + 8, momentum}, {half + 1, -unit + 5, momentum}});

    const Balances loop{{maximum, minimum}, {maximum, maximum}, {maximum, -1}};
    constexpr StockEdge cycle[]{{0, 1}, {1, 2}, {0, 2}};
    constexpr QuantityCount circulation[]{maximum, maximum, -maximum};
    requireSimulationCondition(failures, transportUniformStocks(cycle, circulation, loop, result, &transfers),
                               "Full-scale closed loop debits before combining with receipts");
    expectBalances(failures, "Each stock receives its predecessor unchanged", result, {loop[2], loop[0], loop[1]});
    expectBalances(failures, "The forward transfer can carry minimum signed energy", transfers,
                   {loop[0], loop[1], {-maximum, 1}});
}

void checkRejections(int& failures) {
    const Balances opening{{2, 9}, {1, -5}, {3, 7}};
    const Balances originalResult{{15, -2}}, originalTransfers{{3, -6}, {1, 10}};
    const auto reject = [&](const char* description, const Balances& stock, const std::vector<StockEdge>& edges,
                            const std::vector<QuantityCount>& masses) {
        auto result = originalResult;
        auto transfers = originalTransfers;
        requireSimulationCondition(failures,
                                   !transportUniformStocks(edges, masses, stock, result, &transfers) &&
                                       transfers == originalTransfers && result == originalResult &&
                                       !transportUniformStocks(edges, masses, stock, result) &&
                                       result == originalResult,
                                   description);
    };
    reject("A second withdrawal cannot overdraw an opening stock of two", opening, {{0, 1}, {0, 2}}, {1, 2});
    reject("An arrival of two cannot fund the next withdrawal of two from one", opening, {{0, 1}, {1, 2}}, {2, 2});
    reject("A late invalid index rejects even a zero edge", opening, {{0, 1}, {1, 3}}, {1, 0});
    reject("An edge must have strictly ordered endpoints", opening, {{1, 0}}, {-1});
    reject("A self edge cannot consume stock", opening, {{2, 2}}, {1});
    reject("Missing mass is not zero flux", opening, {{0, 1}}, {});
    reject("Mass cannot be negative", {{-1}}, {}, {});
    reject("An empty stock carries no momentum", {{0, 0, {0, 1, 0}}}, {}, {});
    reject("The most negative request exceeds every donor", {{1}, {maximum}}, {{0, 1}}, {minimum});
    reject("A reverse edge cannot negate minimum energy", {{1}, {1, minimum}}, {{0, 1}}, {-1});
    reject("Final mass overflows by one", {{1}, {maximum}}, {{0, 1}}, {1});
    reject("Two receipts overflow energy by one", {{1, maximum}, {1, 1}, {1}}, {{0, 2}, {1, 2}}, {1, 1});
    reject("The last momentum component underflows at commit", {{1, 0, {0, 0, -1}}, {1, 0, {0, 0, minimum}}}, {{0, 1}},
           {1});

    auto result = originalResult;
    requireSimulationCondition(failures,
                               !transportUniformStocks({}, {}, opening, result, &result) && result == originalResult,
                               "Closing stocks and edge records require distinct destinations");
}

} // namespace

int runUniformTransportTests() {
    int failures = 0;
    checkWithdrawals(failures);
    checkManyOutlets(failures);
    checkWideCounts(failures);
    checkRejections(failures);
    return failures;
}

} // namespace derivean::simulation::test
