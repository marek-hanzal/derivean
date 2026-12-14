#include "isentropic/fn/Isentropic.hpp"
#include "isentropic/fn/EntropyResolution.hpp"
#include "mixture/fn/BracketTrial.hpp"
#include "mixture/fn/ComponentStates.hpp"
#include <algorithm>
#include <cmath>
#include <format>

namespace derivean::simulation::thermodynamics {
namespace isentropic {
namespace {
using mixture::Composition;
using mixture::Result;
using enum ThermodynamicFailure;
constexpr auto occupied = EvaluationPurpose::occupiedVolume;

Result<EntropySample> sample(const Composition& composition, double pressurePascals, double temperatureKelvin) {
    auto equilibria = mixture::evaluateComponents(composition, pressurePascals, temperatureKelvin, occupied);
    if (!equilibria) {
        return std::unexpected(std::move(equilibria.error()));
    }
    const auto lower = mixture::sumContributions(composition, *equilibria);
    if (!lower) {
        return std::unexpected(lower.error());
    }
    const double minimum = lower->entropyJoulesPerKelvin / composition.kilograms;
    double maximum = minimum;
    bool coexistence = false;
    for (std::size_t index = 0; index < equilibria->size(); ++index) {
        const auto& equilibrium = (*equilibria)[index];
        if (!equilibrium.upper) {
            continue;
        }
        if (equilibrium.upper->specificEntropyJoulesPerKilogramKelvin <
            equilibrium.lower.specificEntropyJoulesPerKilogramKelvin) {
            return std::unexpected(
                ThermodynamicError{numericalFailure,
                                   std::format("Entropy decreases on heating through {} K", temperatureKelvin),
                                   {composition.constituents[index].law->component}});
        }
        coexistence = true;
    }
    if (coexistence) {
        const auto upper = mixture::sumContributions(composition, *equilibria, true);
        if (!upper) {
            return std::unexpected(upper.error());
        }
        maximum = upper->entropyJoulesPerKelvin / composition.kilograms;
    }
    if (!std::isfinite(minimum) || !std::isfinite(maximum)) {
        return std::unexpected(ThermodynamicError{
            numericalFailure, std::format("Unrepresentable specific entropy at {} K", temperatureKelvin)});
    }
    return EntropySample{temperatureKelvin, minimum, maximum, std::move(*equilibria)};
}

Result<void> resolveTransition(const Composition& composition, EntropySample& point, double target) {
    std::vector<std::uint32_t> unresolved;
    bool identicalEntropy = false;
    bool freeSolid = false;
    for (std::size_t index = 0; index < point.equilibria.size(); ++index) {
        const auto& equilibrium = point.equilibria[index];
        if (!equilibrium.upper) {
            continue;
        }
        freeSolid |= equilibrium.intermediateSolid.has_value();
        identicalEntropy |= equilibrium.upper->specificEntropyJoulesPerKilogramKelvin ==
                            equilibrium.lower.specificEntropyJoulesPerKilogramKelvin;
        unresolved.push_back(composition.constituents[index].law->component);
    }
    if (unresolved.empty()) {
        return {};
    }
    const double lower = point.lowerEntropyJoulesPerKilogramKelvin;
    const double upper = point.upperEntropyJoulesPerKilogramKelvin;
    if (identicalEntropy || upper == lower ||
        ((freeSolid || unresolved.size() > 1) && target != lower && target != upper)) {
        return std::unexpected(ThermodynamicError{ambiguousState,
                                                  std::format("Multiple phase splits at {} K within [{}, {}] J/(kg K)",
                                                              point.temperatureKelvin, lower, upper),
                                                  std::move(unresolved)});
    }
    // Only the two extremes fix several positive jumps. An interior target fixes exactly one upper
    // endpoint share, which can differ from its liquid fraction (docs/isentropic.md).
    const double share = (target - lower) / (upper - lower);
    if (!(share >= 0 && share <= 1) || (share == 0 && target != lower) || (share == 1 && target != upper)) {
        return std::unexpected(ThermodynamicError{
            numericalFailure, std::format("Unrepresentable phase split at {} K", point.temperatureKelvin),
            std::move(unresolved)});
    }
    for (auto& equilibrium : point.equilibria) {
        if (equilibrium.upper) {
            mixture::selectShare(equilibrium, share);
        }
    }
    return {};
}

Result<ThermodynamicState> report(const Composition& composition, double pressurePascals, const EntropySample& point,
                                  double target, double tolerance) {
    const auto balance = mixture::sumContributions(composition, point.equilibria);
    if (!balance) {
        return std::unexpected(balance.error());
    }
    const double actual = balance->entropyJoulesPerKelvin / composition.kilograms;
    if (!std::isfinite(tolerance) || std::abs(actual - target) > tolerance) {
        return std::unexpected(ThermodynamicError{
            numericalFailure, std::format("Computed {} J/(kg K) at {} K exceeds residual budget {} J/(kg K)", actual,
                                          point.temperatureKelvin, tolerance)});
    }
    return mixture::reportState(composition, pressurePascals, point.temperatureKelvin, point.equilibria, *balance,
                                occupied);
}

Result<ThermodynamicState> solveBranch(const Composition& composition, double pressurePascals, double target,
                                       const EntropySample& colder, const EntropySample& hotter) {
    double minimumKelvin = colder.temperatureKelvin;
    double maximumKelvin = hotter.temperatureKelvin;
    double lower = colder.upperEntropyJoulesPerKilogramKelvin;
    double upper = hotter.lowerEntropyJoulesPerKilogramKelvin;
    const double tolerance = entropyTolerance(lower, upper);
    for (unsigned iteration = 0; iteration < 224; ++iteration) {
        const double temperature =
            mixture::bracketTrial(minimumKelvin, maximumKelvin, lower - target, upper - target, iteration);
        if (!(temperature > minimumKelvin && temperature < maximumKelvin)) {
            break;
        }
        const auto trial = sample(composition, pressurePascals, temperature);
        if (!trial) {
            return std::unexpected(trial.error());
        }
        if (std::ranges::any_of(trial->equilibria, [](const auto& state) {
                return state.upper.has_value();
            })) {
            return std::unexpected(
                ThermodynamicError{numericalFailure, std::format("Unlisted phase transition at {} K", temperature)});
        }
        const double entropy = trial->lowerEntropyJoulesPerKilogramKelvin;
        if (std::abs(entropy - target) <= tolerance) {
            return report(composition, pressurePascals, *trial, target, tolerance);
        }
        if (entropy < target) {
            minimumKelvin = temperature;
            lower = entropy;
        } else {
            maximumKelvin = temperature;
            upper = entropy;
        }
    }
    const double resolution = adjacentTolerance(colder, hotter, minimumKelvin, maximumKelvin, lower, upper);
    const bool chooseLower = minimumKelvin > colder.temperatureKelvin &&
                             (maximumKelvin == hotter.temperatureKelvin || target - lower < upper - target);
    const double temperature = chooseLower ? minimumKelvin : maximumKelvin;
    if (resolution > 0 && temperature > colder.temperatureKelvin && temperature < hotter.temperatureKelvin) {
        const auto nearest = sample(composition, pressurePascals, temperature);
        if (!nearest) {
            return std::unexpected(nearest.error());
        }
        return report(composition, pressurePascals, *nearest, target, resolution);
    }
    return std::unexpected(ThermodynamicError{
        numericalFailure, std::format("No resolved entropy root between {} and {} K, bracket [{}, {}] J/(kg K)",
                                      minimumKelvin, maximumKelvin, lower, upper)});
}

Result<ThermodynamicState> solve(const Composition& composition, double pressurePascals, double target) {
    auto range = mixture::commonRange(composition, pressurePascals, occupied);
    if (!range) {
        return std::unexpected(std::move(range.error()));
    }
    auto& boundaries = range->transitionTemperaturesKelvin;
    if (range->minimumTemperatureKelvin != range->maximumTemperatureKelvin) {
        boundaries.push_back(range->maximumTemperatureKelvin);
    }
    std::optional<EntropySample> previous;
    std::optional<ThermodynamicState> solution;
    for (std::size_t index = 0; index <= boundaries.size(); ++index) {
        const double temperature = index == 0 ? range->minimumTemperatureKelvin : boundaries[index - 1];
        auto point = sample(composition, pressurePascals, temperature);
        if (!point) {
            return std::unexpected(std::move(point.error()));
        }
        const double lower = point->lowerEntropyJoulesPerKilogramKelvin;
        const double upper = point->upperEntropyJoulesPerKilogramKelvin;
        if (previous && previous->upperEntropyJoulesPerKilogramKelvin >= lower) {
            const bool equal = previous->upperEntropyJoulesPerKilogramKelvin == lower;
            if (!equal || target == lower || !increasingContributions(*previous, *point)) {
                return std::unexpected(ThermodynamicError{equal && target == lower ? ambiguousState : numericalFailure,
                                                          std::format("Non-increasing entropy between {} and {} K",
                                                                      previous->temperatureKelvin, temperature)});
            }
        }
        if (target >= lower && target <= upper) {
            // Keep the original upper limits for comparing the next boundary.
            auto selected = *point;
            if (auto resolved = resolveTransition(composition, selected, target); !resolved) {
                return std::unexpected(std::move(resolved.error()));
            }
            auto state =
                report(composition, pressurePascals, selected, target, transitionTolerance(composition, *point));
            if (!state) {
                return state;
            }
            solution = std::move(*state);
        } else if (previous && target > previous->upperEntropyJoulesPerKilogramKelvin && target < lower) {
            auto state = solveBranch(composition, pressurePascals, target, *previous, *point);
            if (!state) {
                return state;
            }
            solution = std::move(*state);
        } else if (target < lower && !previous) {
            return std::unexpected(ThermodynamicError{
                unsupportedState, std::format("Below {} J/(kg K) at the lower limit {} K", lower, temperature)});
        }
        previous = std::move(*point);
    }
    if (!solution) {
        return std::unexpected(ThermodynamicError{
            unsupportedState, std::format("Above {} J/(kg K) at the upper limit {} K",
                                          previous->upperEntropyJoulesPerKilogramKelvin, previous->temperatureKelvin)});
    }
    return std::move(*solution);
}
} // namespace
} // namespace isentropic

mixture::Result<ThermodynamicState> evaluateAtPressureAndEntropy(std::span<const world::ComponentMass> components,
                                                                 std::span<const ComponentLaw> laws,
                                                                 double pressurePascals,
                                                                 double specificEntropyJoulesPerKilogramKelvin) {
    if (!std::isfinite(pressurePascals) || pressurePascals < 0 ||
        !std::isfinite(specificEntropyJoulesPerKilogramKelvin)) {
        return std::unexpected(
            ThermodynamicError{ThermodynamicFailure::invalidInput,
                               "Require finite pressure ≥ 0 Pa and finite specific entropy in J/(kg K)"});
    }
    auto composition = mixture::bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(std::move(composition.error()));
    }
    auto state = isentropic::solve(*composition, pressurePascals, specificEntropyJoulesPerKilogramKelvin);
    if (!state) {
        state.error().reason = std::format("At {} Pa and {} J/(kg K), {}", pressurePascals,
                                           specificEntropyJoulesPerKilogramKelvin, state.error().reason);
    }
    return state;
}
} // namespace derivean::simulation::thermodynamics
