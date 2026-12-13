#include "physical-transfer/fn/TransferArithmetic.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::transfer::detail {
namespace {
bool finiteMomentum(world::Vector3Double momentum) {
    return std::isfinite(momentum.coordinateX) && std::isfinite(momentum.coordinateY) &&
           std::isfinite(momentum.coordinateZ);
}

double updatedValue(double initial, world::CompensatedSum change) {
    world::accumulate(change, initial);
    return world::combined(change);
}

bool lostChange(double initial, double updated, world::CompensatedSum change) {
    return initial == updated && world::combined(change) != 0;
}

std::string checkState(const TransferAmount& amount) {
    const auto mass = world::componentMassKilograms(amount.components);
    if (!std::isfinite(mass) || !std::isfinite(amount.internalEnergyJoules) ||
        !finiteMomentum(amount.momentumKilogramMetersPerSecond) || !std::isfinite(kineticEnergyJoules(amount))) {
        return "non-finite mass, energy or momentum";
    }
    if (mass == 0 &&
        (amount.internalEnergyJoules != 0 || amount.momentumKilogramMetersPerSecond != world::Vector3Double{})) {
        return "empty stock retains energy or momentum";
    }
    return {};
}

double kineticEnergy(double mass, world::Vector3Double momentum) {
    if (momentum == world::Vector3Double{}) {
        return 0;
    }
    if (!(mass > 0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const auto kinetic = [mass](double component) {
        return (component * 0.5) * (component / mass);
    };
    return kinetic(momentum.coordinateX) + kinetic(momentum.coordinateY) + kinetic(momentum.coordinateZ);
}
} // namespace

// Ketcheson, LeVeque & del Razo, Energy conservation (docs/credits.md). Integrate the uniform
// kinetic density over each parcel independently. Opposite momenta can cancel while both carry energy.
double kineticEnergyJoules(const TransferAmount& amount) {
    return kineticEnergy(world::componentMassKilograms(amount.components), amount.momentumKilogramMetersPerSecond);
}

std::string prepareAmount(TransferAmount& amount, bool isRequest) {
    auto& components = amount.components;
    std::ranges::sort(components, {}, &world::ComponentMass::component);
    if (std::ranges::adjacent_find(components, {}, &world::ComponentMass::component) != components.end()) {
        return "duplicate component";
    }
    for (const auto& component : components) {
        if (!std::isfinite(component.kilograms) || component.kilograms < 0) {
            return "invalid component mass in kg";
        }
    }
    if (isRequest && world::componentMassKilograms(components) == 0) {
        if (amount.momentumKilogramMetersPerSecond != world::Vector3Double{} ||
            !std::isfinite(amount.internalEnergyJoules) || amount.internalEnergyJoules < 0) {
            return "energy-only transfer requires finite nonnegative joules and zero momentum";
        }
        return {};
    }
    return checkState(amount);
}

std::expected<TransferAmount, std::string> scaledAmount(const TransferAmount& amount, double fraction) {
    auto result = amount;
    for (auto& component : result.components) {
        const double original = component.kilograms;
        component.kilograms *= fraction;
        if (original != 0 && component.kilograms == 0) {
            return std::unexpected("unrepresentable allocated component mass");
        }
    }
    result.internalEnergyJoules *= fraction;
    const auto momentum = amount.momentumKilogramMetersPerSecond;
    result.momentumKilogramMetersPerSecond = world::scaleVector(momentum, fraction);
    const auto scaled = result.momentumKilogramMetersPerSecond;
    if ((amount.internalEnergyJoules != 0 && result.internalEnergyJoules == 0) ||
        (momentum.coordinateX != 0 && scaled.coordinateX == 0) ||
        (momentum.coordinateY != 0 && scaled.coordinateY == 0) ||
        (momentum.coordinateZ != 0 && scaled.coordinateZ == 0)) {
        return std::unexpected("unrepresentable allocated energy or momentum");
    }
    return result;
}

namespace {
void addInventory(TransferSums& sums, const TransferAmount& amount, double direction) {
    for (const auto& component : amount.components) {
        world::accumulate(sums.components[component.component], direction * component.kilograms);
    }
    world::accumulate(sums.internalEnergy, direction * amount.internalEnergyJoules);
    const auto momentum = amount.momentumKilogramMetersPerSecond;
    world::accumulate(sums.momentumX, direction * momentum.coordinateX);
    world::accumulate(sums.momentumY, direction * momentum.coordinateY);
    world::accumulate(sums.momentumZ, direction * momentum.coordinateZ);
}

world::Vector3Double frameVelocity(const TransferAmount& initial, const TransferAmount& firstParcel) {
    const auto& reference = world::componentMassKilograms(initial.components) > 0 ? initial : firstParcel;
    const auto mass = world::componentMassKilograms(reference.components);
    const auto momentum = reference.momentumKilogramMetersPerSecond;
    return {momentum.coordinateX / mass, momentum.coordinateY / mass, momentum.coordinateZ / mass};
}
} // namespace

void addAmount(TransferSums& sums, const TransferAmount& amount, double direction) {
    addInventory(sums, amount, direction);
    world::accumulate(sums.kineticEnergy, direction * kineticEnergyJoules(amount));
}

void addChange(StockChange& change, const TransferAmount& initial, const TransferAmount& amount, double direction) {
    addInventory(change.amounts, amount, direction);
    const double mass = world::componentMassKilograms(amount.components);
    if (mass == 0) {
        change.withdrawsStandaloneEnergy |= direction < 0 && amount.internalEnergyJoules > 0;
        return;
    }
    if (!change.frameVelocity) {
        change.frameVelocity = frameVelocity(initial, amount);
    }
    // Express each parcel relative to the stock's initial velocity (first arrival for an empty stock).
    // Dividing a rounded momentum and multiplying back may not reproduce the original component.
    const auto relative = [mass](double momentum, double velocity) {
        return momentum == mass * velocity || momentum / mass == velocity ? 0.0 : std::fma(-mass, velocity, momentum);
    };
    const auto velocity = *change.frameVelocity;
    const auto momentum = amount.momentumKilogramMetersPerSecond;
    const world::Vector3Double local{relative(momentum.coordinateX, velocity.coordinateX),
                                     relative(momentum.coordinateY, velocity.coordinateY),
                                     relative(momentum.coordinateZ, velocity.coordinateZ)};
    world::accumulate(change.relativeMomentumX, direction * local.coordinateX);
    world::accumulate(change.relativeMomentumY, direction * local.coordinateY);
    world::accumulate(change.relativeMomentumZ, direction * local.coordinateZ);
    world::accumulate(change.amounts.kineticEnergy, direction * kineticEnergy(mass, local));
}

std::expected<TransferAmount, std::string> changedAmount(const TransferAmount& initial, const StockChange& update) {
    const auto& change = update.amounts;
    auto updated = initial;
    for (const auto& [key, difference] : change.components) {
        auto component = std::ranges::lower_bound(updated.components, key, {}, &world::ComponentMass::component);
        if (component == updated.components.end() || component->component != key) {
            component = updated.components.insert(component, {key, 0});
        }
        const double kilograms = updatedValue(component->kilograms, difference);
        if (kilograms < 0 || !std::isfinite(kilograms) || lostChange(component->kilograms, kilograms, difference)) {
            return std::unexpected("component " + std::to_string(key) + " overdrawn or unrepresentable in kg");
        }
        component->kilograms = kilograms;
    }
    const auto original = initial.momentumKilogramMetersPerSecond;
    const world::Vector3Double momentum{updatedValue(original.coordinateX, change.momentumX),
                                        updatedValue(original.coordinateY, change.momentumY),
                                        updatedValue(original.coordinateZ, change.momentumZ)};
    if (lostChange(original.coordinateX, momentum.coordinateX, change.momentumX) ||
        lostChange(original.coordinateY, momentum.coordinateY, change.momentumY) ||
        lostChange(original.coordinateZ, momentum.coordinateZ, change.momentumZ)) {
        return std::unexpected("unrepresentable stock momentum change");
    }
    updated.momentumKilogramMetersPerSecond = momentum;
    // In the stock frame K starts at zero. The common translation cancels by mass and momentum
    // conservation. U' = U + sum(signed parcel energies in this frame) - K' in this frame.
    auto energy = change.internalEnergy;
    world::accumulate(energy, change.kineticEnergy.sum);
    world::accumulate(energy, change.kineticEnergy.remainder);
    const double remaining = world::componentMassKilograms(updated.components);
    if (remaining > 0) {
        const world::Vector3Double local{world::combined(update.relativeMomentumX),
                                         world::combined(update.relativeMomentumY),
                                         world::combined(update.relativeMomentumZ)};
        world::accumulate(energy, -kineticEnergy(remaining, local));
    }
    updated.internalEnergyJoules = updatedValue(initial.internalEnergyJoules, energy);
    if (lostChange(initial.internalEnergyJoules, updated.internalEnergyJoules, energy)) {
        return std::unexpected("unrepresentable stock energy change");
    }
    if (auto reason = checkState(updated); !reason.empty()) {
        return std::unexpected(std::move(reason));
    }
    return updated;
}
} // namespace derivean::simulation::transfer::detail
