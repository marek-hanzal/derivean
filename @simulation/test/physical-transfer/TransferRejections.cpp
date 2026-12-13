#include "SimulationTestSupport.hpp"
#include "interval/fn/Intervals.hpp"
#include "physical-transfer/fn/ComputeBalance.hpp"
#include "physical-transfer/fn/ResolveTransfers.hpp"
#include <array>
#include <limits>
#include <string_view>

namespace derivean::simulation::test {
namespace {
using namespace transfer;

void requireRejection(int& failures, const auto& result, std::string_view expected,
                      std::source_location location = std::source_location::current()) {
    const std::string detail =
        "Expected rejection containing '" + std::string(expected) + "', got " + (result ? "success" : result.error());
    requireSimulationCondition(failures, !result && result.error().contains(expected), detail.c_str(), location);
}

void checkCausality(int& failures) {
    const auto root = interval::rootInterval(1);
    auto tail = root;
    for (int level = 0; level < 3; ++level) {
        tail = interval::intervalPart(tail, 999999, 1000000).value();
    }
    const auto earlier = interval::bindPosition(tail, {1, 400}).value();
    const auto later = interval::bindPosition(tail, {1, 200}).value();
    const std::array stocks{TransferStock{1, {{{0, 1}}, 1}}, TransferStock{2, {}}, TransferStock{3, {}}};
    const TransferRequest send{3, earlier, 1, 2, stocks[0].amount};
    const TransferRequest relay{2, later, 2, 3, stocks[0].amount};
    const auto result = resolveTransfers(stocks, std::array{relay, send}).value();
    requireSimulationCondition(failures,
                               result.approved[0].identity == 3 && result.stocks[2].amount == stocks[0].amount,
                               "An earlier arrival funds a later debit 1/400 of the final 1e-18 apart");
    auto concurrent = relay;
    concurrent.position = earlier;
    requireRejection(failures, resolveTransfers(stocks, std::array{send, concurrent}), "source 2");
    auto unrelated = relay;
    unrelated.position.interval = interval::rootInterval(2);
    requireRejection(failures, resolveTransfers(stocks, std::array{send, unrelated}), "unrelated position");
    auto invalid = send;
    invalid.position.coordinate = {1, 0};
    requireRejection(failures, resolveTransfers(stocks, std::array{invalid}), "invalid or unrelated position");
    auto first = send;
    auto second = send;
    first.position = interval::bindPosition(interval::intervalPart(root, 0, 2).value(), {1, 1}).value();
    second.position = interval::bindPosition(interval::intervalPart(root, 1, 2).value(), {0, 1}).value();
    requireRejection(failures, resolveTransfers(stocks, std::array{first, second}), "duplicate transfer");
    auto lateFailure = relay;
    lateFailure.amount.components[0].kilograms = 2;
    requireRejection(failures, resolveTransfers(stocks, std::array{send, lateFailure}), "overdrawn");
    requireSimulationCondition(failures,
                               resolveTransfers(stocks, std::array{send, relay}).value().stocks == result.stocks,
                               "A rejected second position leaves no partial change on retry");
}

void checkQuantities(int& failures) {
    const auto position = interval::bindPosition(interval::rootInterval(1), {1, 2}).value();
    const std::array stocks{TransferStock{1, {{{4, 2}}, 4, {0, 0, 2}}}, TransferStock{2, {{{4, 1}}, 3}}};
    const auto attempt = [&](const TransferAmount& amount) {
        return resolveTransfers(stocks, std::array{TransferRequest{1, position, 1, 2, amount}});
    };
    constexpr double infinity = std::numeric_limits<double>::infinity();
    constexpr double missing = std::numeric_limits<double>::quiet_NaN();
    requireRejection(failures, attempt({{{4, -1}}}), "invalid component");
    requireRejection(failures, attempt({{{4, missing}}}), "invalid component");
    requireRejection(failures, attempt({{{4, 1}, {4, 1}}}), "duplicate component");
    requireRejection(failures, attempt({{{5, 1}}}), "component 5 overdrawn");
    requireRejection(failures, attempt({{{4, 2}}, 3, {0, 0, 2}}), "empty stock");
    requireRejection(failures, attempt({{{4, 1}}, 2, {infinity, 0, 0}}), "non-finite");
    requireRejection(failures, attempt({{}, 1, {1, 0, 0}}), "zero momentum");
    requireRejection(failures, attempt({{}, -1}), "nonnegative");
    requireRejection(failures, attempt({{}, 5}), "energy overdrawn");
    requireRejection(failures, attempt({{}, missing}), "finite");
    requireRejection(failures, attempt({{}, 1e-30}), "unrepresentable stock energy");
    const auto withdrawal = TransferRequest{1, position, 1, 2, {{{4, 1.5}}, 3, {0, 0, 1.5}}};
    auto second = withdrawal;
    second.identity = 2;
    requireRejection(failures, resolveTransfers(stocks, std::array{withdrawal, second}), "overdrawn");
    second.recipient = 99;
    requireRejection(failures, resolveTransfers(stocks, std::array{second}), "invalid endpoints");
    second.recipient = 1;
    requireRejection(failures, resolveTransfers(stocks, std::array{second}), "invalid endpoints");
    requireRejection(failures, resolveTransfers(std::array{stocks[0], stocks[0]}, {}), "duplicate stock");
    const auto request = std::array{withdrawal};
    const auto allocate = [&](const std::vector<double>& fractions) {
        return resolveTransfers(stocks, request, [&](auto, auto) {
            return fractions;
        });
    };
    requireRejection(failures, allocate({}), "one allocation");
    for (double fraction : {-1.0, 1.01, missing, infinity}) {
        requireRejection(failures, allocate({fraction}), "invalid allocation");
    }
    const auto denied = allocate({0}).value();
    requireSimulationCondition(failures, denied.approved.empty() && denied.balance.before == denied.balance.after,
                               "Zero allocation has no effect");
    auto rejection = [](auto, auto) -> std::expected<std::vector<double>, std::string> {
        return std::unexpected("allocation failure");
    };
    requireRejection(failures, resolveTransfers(stocks, request, rejection), "allocation failure");
}

void checkCorruption(int& failures) {
    const std::array before{TransferStock{3, {{{4, 2}, {7, 1e-25}}, 9, {1, 2, 3}}}};
    auto after = before;
    after.front().amount.components.back().kilograms = 0;
    requireRejection(failures, transfer::detail::computeBalance(before, after, {}), "component 7");
    after = before;
    after.front().amount.internalEnergyJoules -= 1;
    requireRejection(failures, transfer::detail::computeBalance(before, after, {}), "total energy");
    after = before;
    after.front().amount.momentumKilogramMetersPerSecond.coordinateY *= -1;
    requireRejection(failures, transfer::detail::computeBalance(before, after, {}), "momentum");
}
} // namespace

int checkTransferRejections() {
    int failures = 0;
    checkCausality(failures);
    checkQuantities(failures);
    checkCorruption(failures);
    return failures;
}
} // namespace derivean::simulation::test
