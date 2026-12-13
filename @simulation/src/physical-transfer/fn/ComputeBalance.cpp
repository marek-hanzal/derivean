#include "physical-transfer/fn/ComputeBalance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "physical-transfer/fn/TransferArithmetic.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::transfer::detail {
namespace {
double totalEnergy(const TransferSums& sums) {
    auto energy = sums.internalEnergy;
    world::accumulate(energy, sums.kineticEnergy.sum);
    world::accumulate(energy, sums.kineticEnergy.remainder);
    return world::combined(energy);
}

std::expected<TransferTotals, std::string> totals(const TransferSums& sums) {
    TransferTotals result;
    result.totalEnergyJoules = totalEnergy(sums);
    result.momentumKilogramMetersPerSecond = {world::combined(sums.momentumX), world::combined(sums.momentumY),
                                              world::combined(sums.momentumZ)};
    const auto momentum = result.momentumKilogramMetersPerSecond;
    if (!std::isfinite(result.totalEnergyJoules) || !std::isfinite(momentum.coordinateX) ||
        !std::isfinite(momentum.coordinateY) || !std::isfinite(momentum.coordinateZ)) {
        return std::unexpected("non-finite total energy or momentum");
    }
    for (const auto& [key, mass] : sums.components) {
        const auto kilograms = world::combined(mass);
        if (!std::isfinite(kilograms)) {
            return std::unexpected("non-finite total component mass");
        }
        if (kilograms != 0) {
            result.components.push_back({key, kilograms});
        }
    }
    return result;
}

bool closes(double residual, double scale) {
    // Per quantity, allow for the three velocity products and sums, internal energy recovery,
    // and rounding both stored endpoints. No absolute floor that could hide a trace component.
    constexpr double relativeTolerance = 32 * std::numeric_limits<double>::epsilon();
    return std::isfinite(residual) && std::isfinite(scale) && std::abs(residual) <= relativeTolerance * scale;
}
} // namespace

std::expected<TransferBalance, std::string> computeBalance(std::span<const TransferStock> before,
                                                           std::span<const TransferStock> after,
                                                           std::span<const ApprovedTransfer> approved) {
    TransferSums residual;
    TransferSums initial;
    TransferSums final;
    TransferSums incoming;
    TransferSums outgoing;
    world::Vector3Double momentumScale{};
    double energyScale = 0;
    const auto measureAmount = [&](TransferSums& sums, const TransferAmount& amount, double direction) {
        addAmount(sums, amount, 1);
        addAmount(residual, amount, direction);
        const auto momentum = amount.momentumKilogramMetersPerSecond;
        momentumScale.coordinateX += std::abs(momentum.coordinateX);
        momentumScale.coordinateY += std::abs(momentum.coordinateY);
        momentumScale.coordinateZ += std::abs(momentum.coordinateZ);
        energyScale += std::abs(amount.internalEnergyJoules) + kineticEnergyJoules(amount);
    };
    for (const auto& stock : before) {
        measureAmount(initial, stock.amount, 1);
    }
    for (const auto& stock : after) {
        measureAmount(final, stock.amount, -1);
    }
    // Internal transfers cancel. Reconstruct the external budget from the accepted parcels alone.
    for (const auto& flow : approved) {
        if (flow.source == externalArea) {
            measureAmount(incoming, flow.amount, 1);
        } else if (flow.recipient == externalArea) {
            measureAmount(outgoing, flow.amount, -1);
        }
    }
    for (const auto& [key, mass] : residual.components) {
        const double available = world::combined(initial.components[key]) + world::combined(incoming.components[key]);
        if (!closes(world::combined(mass), available)) {
            return std::unexpected("unbalanced component " + std::to_string(key) + " in kg");
        }
    }
    if (!closes(totalEnergy(residual), energyScale)) {
        return std::unexpected("unbalanced total energy in J");
    }
    if (!closes(world::combined(residual.momentumX), momentumScale.coordinateX) ||
        !closes(world::combined(residual.momentumY), momentumScale.coordinateY) ||
        !closes(world::combined(residual.momentumZ), momentumScale.coordinateZ)) {
        return std::unexpected("unbalanced momentum in kg m/s");
    }
    TransferBalance balance;
    for (const auto& [source, target] : {std::pair{&initial, &balance.before},
                                         {&final, &balance.after},
                                         {&incoming, &balance.incoming},
                                         {&outgoing, &balance.outgoing}}) {
        auto result = totals(*source);
        if (!result) {
            return std::unexpected(result.error());
        }
        *target = std::move(*result);
    }
    return balance;
}
} // namespace derivean::simulation::transfer::detail
