#include "mixture/fn/BracketTrial.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include <format>

namespace derivean::simulation::thermodynamics {
namespace mixture {
namespace {
using enum ThermodynamicFailure;

double volumeResidual(const PressureTrial& trial, Inventory inventory) {
    return trial.balance.volumeCubicMeters - inventory.volumeCubicMeters;
}

bool balanced(const PressureTrial& trial, Inventory inventory, double pressurePascals) {
    return !trial.outsideTemperatureRange && !trial.outsideIntersectionEnergyRange &&
           withinResidualBudgets(trial, inventory, pressurePascals);
}

Result<ThermodynamicState> recoverState(const Composition& composition, Inventory inventory, double pressurePascals,
                                        const PressureTrial& trial) {
    if (!trial.ambiguousComponents.empty()) {
        return std::unexpected(ThermodynamicError{
            ambiguousState,
            std::format("Multiple phase splits match {} m³ and {} J at {} Pa and {} K", inventory.volumeCubicMeters,
                        inventory.internalEnergyJoules, pressurePascals, trial.temperatureKelvin),
            trial.ambiguousComponents});
    }
    // Preserve the supplied extensive values after checking both sums, including the volume used for density.
    Balance balance = trial.balance;
    balance.volumeCubicMeters = inventory.volumeCubicMeters;
    balance.internalEnergyJoules = inventory.internalEnergyJoules;
    return reportState(composition, pressurePascals, trial.temperatureKelvin, trial.equilibria, balance,
                       EvaluationPurpose::occupiedVolume);
}

bool hasEnthalpySolution(const Result<PressureTrial>& trial) {
    return trial && !trial->outsideTemperatureRange;
}

bool fatalError(const Result<PressureTrial>& trial) {
    return !trial && trial.error().failure != unsupportedState;
}

Result<ThermodynamicState> resolvePressureBracket(const Composition& composition, Inventory inventory, double lower,
                                                  double upper, const PressureTrial& left, const PressureTrial& right) {
    const bool atLimit = left.outsideTemperatureRange || right.outsideTemperatureRange;
    const bool bracketed = volumeResidual(left, inventory) > 0 && volumeResidual(right, inventory) < 0;
    if ((!atLimit && bracketed) || withinResidualBudgets(left, inventory, lower) ||
        withinResidualBudgets(right, inventory, upper)) {
        // A rounded transition can jump across zero between adjacent pressures. Probe
        // powers of two first, then fill their gaps with odd multiples of the spacing.
        // Keep the pressure work within the existing energy budget on this inventory.
        const double workResolution = 2 * std::max(energyTolerance(left.balance, inventory, lower),
                                                   energyTolerance(right.balance, inventory, upper));
        for (int multiple = 1; multiple < 512; multiple += 2) {
            for (const auto& [center, end] : {std::pair{upper, composition.maximumPressurePascals},
                                              std::pair{lower, composition.minimumPressurePascals}}) {
                const double step = std::nextafter(center, end) - center;
                for (int bit = 0; step != 0 && bit < std::numeric_limits<double>::digits; ++bit) {
                    const double offset = std::ldexp(step * multiple, bit);
                    const double pressure = center + offset;
                    if (std::abs(offset) * inventory.volumeCubicMeters > workResolution ||
                        pressure < composition.minimumPressurePascals ||
                        pressure > composition.maximumPressurePascals) {
                        break;
                    }
                    const auto trial = solveIsobar(composition, inventory, pressure);
                    if (fatalError(trial)) {
                        return std::unexpected(trial.error());
                    }
                    if (!trial) {
                        break;
                    }
                    if (balanced(*trial, inventory, pressure)) {
                        return recoverState(composition, inventory, pressure, *trial);
                    }
                }
            }
        }
    }
    if (atLimit) {
        const auto& limited = left.outsideTemperatureRange ? left : right;
        return std::unexpected(ThermodynamicError{
            unsupportedState,
            std::format("No joint balance at {} m³ and {} J, reached temperature limit {} K between {} and {} Pa",
                        inventory.volumeCubicMeters, inventory.internalEnergyJoules, limited.temperatureKelvin, lower,
                        upper)});
    }
    return std::unexpected(ThermodynamicError{
        numericalFailure, std::format("Unresolved volume residuals {} and {} m³ at {} and {} Pa for {} J",
                                      volumeResidual(left, inventory), volumeResidual(right, inventory), lower, upper,
                                      inventory.internalEnergyJoules)});
}

Result<ThermodynamicState> refinePressure(const Composition& composition, Inventory inventory, double lower,
                                          double upper, Result<PressureTrial> left, Result<PressureTrial> right,
                                          bool preferCovered, std::optional<std::pair<double, double>>& alternative) {
    // A saved interval needs the same interior search as the initial domain.
    // The law may reject one endpoint and reach a temperature limit at the other.
    for (unsigned divisions = 2;
         divisions <= 32 && !hasEnthalpySolution(left) && !hasEnthalpySolution(right) && lower < upper;
         divisions *= 2) {
        for (unsigned offset = 1; offset < divisions; offset += 2) {
            const double pressure = std::lerp(lower, upper, static_cast<double>(offset) / divisions);
            auto interior = solveIsobar(composition, inventory, pressure);
            if (fatalError(interior)) {
                return std::unexpected(interior.error());
            }
            if (!hasEnthalpySolution(interior)) {
                continue;
            }
            if (balanced(*interior, inventory, pressure)) {
                return recoverState(composition, inventory, pressure, *interior);
            }
            if (volumeResidual(*interior, inventory) > 0) {
                lower = pressure;
                left = std::move(interior);
            } else {
                upper = pressure;
                right = std::move(interior);
            }
            break;
        }
    }

    for (unsigned iteration = 0; iteration < 256; ++iteration) {
        const bool coveredLeft = hasEnthalpySolution(left);
        const bool coveredRight = hasEnthalpySolution(right);
        if (!coveredLeft && !coveredRight && (!left || !right)) {
            break;
        }
        const double pressure =
            coveredLeft && coveredRight
                ? bracketTrial(lower, upper, volumeResidual(*left, inventory), volumeResidual(*right, inventory),
                               iteration, composition.constituents)
                : std::midpoint(lower, upper);
        if (!(pressure > lower && pressure < upper)) {
            break;
        }
        auto trial = solveIsobar(composition, inventory, pressure);
        if (fatalError(trial) || (!trial && coveredLeft == coveredRight)) {
            return std::unexpected(trial.error());
        }
        if (trial && balanced(*trial, inventory, pressure)) {
            return recoverState(composition, inventory, pressure, *trial);
        }
        // A temperature limit gives a volume but can break the enthalpy solution into
        // disjoint intervals. Preserve the covered side first. Retain the other interval
        // if the volume points into it, instead of assuming it contains no solution.
        bool advanceLower = trial ? volumeResidual(*trial, inventory) > 0 : !coveredLeft;
        if (!hasEnthalpySolution(trial) && coveredLeft != coveredRight) {
            if (preferCovered && advanceLower == coveredLeft && !alternative) {
                alternative = advanceLower ? std::pair{pressure, upper} : std::pair{lower, pressure};
            }
            if (preferCovered || (trial && std::abs(volumeResidual(*trial, inventory)) <= volumeTolerance(inventory))) {
                advanceLower = !coveredLeft;
            }
        }
        if (advanceLower) {
            lower = pressure;
            left = std::move(trial);
        } else {
            upper = pressure;
            right = std::move(trial);
        }
    }
    if (!left || !right) {
        return std::unexpected(!left ? left.error() : right.error());
    }
    return resolvePressureBracket(composition, inventory, lower, upper, *left, *right);
}

Result<ThermodynamicState> solvePressure(const Composition& composition, Inventory inventory) {
    double lower = composition.minimumPressurePascals;
    double upper = composition.maximumPressurePascals;
    if (lower > upper) {
        return std::unexpected(ThermodynamicError{
            unsupportedState, std::format("No common pressure range between {} and {} Pa", lower, upper)});
    }
    if (!std::isfinite(upper * inventory.volumeCubicMeters)) {
        return std::unexpected(
            ThermodynamicError{numericalFailure, std::format("Pressure work at {} Pa for {} m³ exceeds finite J", upper,
                                                             inventory.volumeCubicMeters)});
    }
    auto left = solveIsobar(composition, inventory, lower);
    if (fatalError(left)) {
        return std::unexpected(left.error());
    }
    auto right = solveIsobar(composition, inventory, upper);
    if (fatalError(right)) {
        return std::unexpected(right.error());
    }
    if (left && balanced(*left, inventory, lower)) {
        if (upper != lower && right && balanced(*right, inventory, upper)) {
            return std::unexpected(ThermodynamicError{
                ambiguousState, std::format("Both {} Pa and {} Pa satisfy {} m³ and {} J", lower, upper,
                                            inventory.volumeCubicMeters, inventory.internalEnergyJoules)});
        }
        return recoverState(composition, inventory, lower, *left);
    }
    if (right && balanced(*right, inventory, upper)) {
        return recoverState(composition, inventory, upper, *right);
    }
    if ((hasEnthalpySolution(left) && volumeResidual(*left, inventory) < 0) ||
        (hasEnthalpySolution(right) && volumeResidual(*right, inventory) > 0)) {
        return std::unexpected(ThermodynamicError{
            unsupportedState, std::format("No occupied solution for {} m³ and {} J in [{}, {}] Pa",
                                          inventory.volumeCubicMeters, inventory.internalEnergyJoules, lower, upper)});
    }

    std::optional<std::pair<double, double>> alternative;
    auto result =
        refinePressure(composition, inventory, lower, upper, std::move(left), std::move(right), true, alternative);
    if (!result && result.error().failure == unsupportedState && alternative) {
        const auto [start, finish] = *alternative;
        return refinePressure(composition, inventory, start, finish, solveIsobar(composition, inventory, start),
                              solveIsobar(composition, inventory, finish), false, alternative);
    }
    return result;
}
} // namespace
} // namespace mixture

mixture::Result<ThermodynamicState> recoverFromVolumeAndEnergy(std::span<const world::ComponentMass> components,
                                                               std::span<const ComponentLaw> laws,
                                                               double volumeCubicMeters, double internalEnergyJoules) {
    if (!(volumeCubicMeters > 0) || !std::isfinite(volumeCubicMeters) || !std::isfinite(internalEnergyJoules)) {
        return std::unexpected(ThermodynamicError{ThermodynamicFailure::invalidInput,
                                                  std::format("Invalid occupied volume {} m³ or internal energy {} J",
                                                              volumeCubicMeters, internalEnergyJoules)});
    }
    const auto composition = mixture::bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(composition.error());
    }
    auto result = mixture::solvePressure(*composition, {volumeCubicMeters, internalEnergyJoules});
    if (!result && result.error().components.empty()) {
        for (const auto& constituent : composition->constituents) {
            result.error().components.push_back(constituent.law->component);
        }
    }
    return result;
}
} // namespace derivean::simulation::thermodynamics
