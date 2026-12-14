#include "mixture/fn/BracketTrial.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include <format>

namespace derivean::simulation::thermodynamics::mixture {
namespace {
Result<PressureTrial> sample(const Composition& composition, double pressurePascals, double temperatureKelvin) {
    auto equilibria =
        evaluateComponents(composition, pressurePascals, temperatureKelvin, EvaluationPurpose::occupiedVolume);
    if (!equilibria) {
        return std::unexpected(equilibria.error());
    }
    const auto balance = sumContributions(composition, *equilibria);
    if (!balance) {
        return std::unexpected(balance.error());
    }
    return PressureTrial{temperatureKelvin, std::move(*equilibria), *balance};
}

bool hasJump(const PressureTrial& trial) {
    return std::ranges::any_of(trial.equilibria, [](const auto& equilibrium) {
        return equilibrium.upper.has_value();
    });
}

Result<PressureTrial> solveBranch(const Composition& composition, Inventory inventory, double pressurePascals,
                                  PressureTrial lower, PressureTrial upper) {
    using enum ThermodynamicFailure;
    double negative = enthalpyResidual(lower.balance, inventory, pressurePascals);
    double positive = enthalpyResidual(upper.balance, inventory, pressurePascals);
    const double branchRoundoff = 16 * std::numeric_limits<double>::epsilon() * std::max(-negative, positive);
    const double branchSlope = (positive - negative) / (upper.temperatureKelvin - lower.temperatureKelvin);
    for (unsigned iteration = 0; iteration < 224; ++iteration) {
        const double temperature =
            bracketTrial(lower.temperatureKelvin, upper.temperatureKelvin, negative, positive, iteration);
        if (!(temperature > lower.temperatureKelvin && temperature < upper.temperatureKelvin)) {
            break;
        }
        auto trial = sample(composition, pressurePascals, temperature);
        if (!trial) {
            return trial;
        }
        if (hasJump(*trial)) {
            return std::unexpected(ThermodynamicError{
                numericalFailure, std::format("Unlisted transition at {} Pa and {} K", pressurePascals, temperature)});
        }
        const double residual = enthalpyResidual(trial->balance, inventory, pressurePascals);
        if (std::abs(residual) <= energyTolerance(trial->balance, inventory, pressurePascals)) {
            return trial;
        }
        if (residual < 0) {
            lower = std::move(*trial);
            negative = residual;
        } else {
            upper = std::move(*trial);
            positive = residual;
        }
    }
    auto& nearest = -negative < positive ? lower : upper;
    if (std::nextafter(lower.temperatureKelvin, upper.temperatureKelvin) == upper.temperatureKelvin) {
        // A short branch can span few temperature steps. Bound the nearest residual by
        // half the measured gap and cap it independently using the original branch.
        const double stepKelvin = upper.temperatureKelvin - lower.temperatureKelvin;
        const double resolution = std::max(branchRoundoff, branchSlope * stepKelvin);
        nearest.adjacentEnthalpyResolutionJoules = std::min(resolution, (positive - negative) / 2);
    }
    if (std::min(-negative, positive) <= std::max(nearest.adjacentEnthalpyResolutionJoules,
                                                  energyTolerance(nearest.balance, inventory, pressurePascals))) {
        return std::move(nearest);
    }
    return std::unexpected(ThermodynamicError{
        numericalFailure, std::format("Enthalpy residuals {} and {} J at {} Pa between {} and {} K", negative, positive,
                                      pressurePascals, lower.temperatureKelvin, upper.temperatureKelvin)});
}
} // namespace

Result<PressureTrial> solveIsobar(const Composition& composition, Inventory inventory, double pressurePascals) {
    auto range = commonRange(composition, pressurePascals, EvaluationPurpose::occupiedVolume);
    if (!range) {
        return std::unexpected(range.error());
    }
    auto& boundaries = range->transitionTemperaturesKelvin;
    if (range->minimumTemperatureKelvin != range->maximumTemperatureKelvin) {
        boundaries.push_back(range->maximumTemperatureKelvin);
    }
    std::optional<PressureTrial> previous;
    for (std::size_t index = 0; index <= boundaries.size(); ++index) {
        const double temperature = index == 0 ? range->minimumTemperatureKelvin : boundaries[index - 1];
        auto trial = sample(composition, pressurePascals, temperature);
        if (!trial) {
            return trial;
        }
        const double below = enthalpyResidual(trial->balance, inventory, pressurePascals);
        if (below > 0) {
            if (previous) {
                return solveBranch(composition, inventory, pressurePascals, std::move(*previous), std::move(*trial));
            }
            // Only a direction for the outer pressure bracket. A temperature limit cannot supply missing energy.
            trial->outsideTemperatureRange = true;
            return trial;
        }
        if (hasJump(*trial)) {
            const auto upper = sumContributions(composition, trial->equilibria, true);
            if (!upper) {
                return std::unexpected(upper.error());
            }
            const double above = enthalpyResidual(*upper, inventory, pressurePascals);
            if (above >= 0) {
                return solveCoexistence(composition, inventory, pressurePascals, std::move(*trial), *upper);
            }
            if (above < below) {
                return std::unexpected(
                    ThermodynamicError{ThermodynamicFailure::numericalFailure,
                                       std::format("Decreasing enthalpy across transition at {} Pa and {} K",
                                                   pressurePascals, temperature)});
            }
            // Summing separate solid and liquid volumes can put H* above
            // the melt vertex even though U* is still inside the triangle.
            // Test the energy section at this temperature before heating.
            if (inventory.internalEnergyJoules <= upper->internalEnergyJoules &&
                inventory.volumeCubicMeters - upper->volumeCubicMeters <= volumeTolerance(inventory) &&
                std::ranges::any_of(trial->equilibria, [](const auto& state) {
                    return state.intermediateSolid &&
                           state.upper->specificInternalEnergyJoulesPerKilogram >
                               std::max(state.lower.specificInternalEnergyJoulesPerKilogram,
                                        state.intermediateSolid->specificInternalEnergyJoulesPerKilogram);
                })) {
                auto intersection = solveCoexistence(composition, inventory, pressurePascals, *trial, *upper);
                if (!intersection || withinResidualBudgets(*intersection, inventory, pressurePascals)) {
                    return intersection;
                }
            }
            for (auto& equilibrium : trial->equilibria) {
                if (equilibrium.upper) {
                    selectShare(equilibrium, 1);
                }
            }
            trial->balance = *upper;
        } else if (below == 0) {
            return trial;
        }
        previous = std::move(*trial);
    }
    previous->outsideTemperatureRange = true;
    return std::move(*previous);
}
} // namespace derivean::simulation::thermodynamics::mixture
