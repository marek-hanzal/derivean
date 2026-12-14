#include "hydrostatic-material/fn/TransitionPressure.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "hydrostatic-material/schema/TransitionSample.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numeric>

namespace derivean::simulation::hydrostatic {
namespace {
using thermodynamics::ComponentLaw;
using thermodynamics::ThermodynamicError;
using thermodynamics::ThermodynamicFailure;
using thermodynamics::ThermodynamicState;
constexpr auto occupied = thermodynamics::EvaluationPurpose::occupiedVolume;
constexpr unsigned localSearchSteps = 16;
constexpr unsigned maximumNeighborSteps = 4096;

std::vector<TransitionSample> transitions(const ComponentLaw& law, double pressure, bool includeSolids) {
    std::vector<TransitionSample> result;
    const auto range = law.temperatureRange(pressure, occupied);
    if (!range) {
        return result;
    }
    for (double temperature : range->transitionTemperaturesKelvin) {
        const auto phases = law.evaluate(pressure, temperature, occupied);
        if (!phases || !phases->upper) {
            continue;
        }
        const auto& lower = phases->lower;
        const auto& upper = *phases->upper;
        const bool melting = lower.liquidMassFraction != upper.liquidMassFraction;
        if (!includeSolids && !melting) {
            continue;
        }
        // Clapeyron, Benjelloun §5 (39)–(45), docs/credits.md#equilibrium-of-condensed-mixtures.
        // On heating a denser solid may replace the original solid. Keep the sign of Δv.
        const double entropy =
            upper.specificEntropyJoulesPerKilogramKelvin - lower.specificEntropyJoulesPerKilogramKelvin;
        const double volume = (upper.solidVolumeCubicMetersPerKilogram - lower.solidVolumeCubicMetersPerKilogram) +
                              (upper.liquidVolumeCubicMetersPerKilogram - lower.liquidVolumeCubicMetersPerKilogram);
        if (entropy > 0 && volume != 0 && std::isfinite(entropy / volume)) {
            result.push_back({pressure, temperature, entropy / volume, melting});
        }
    }
    return result;
}

bool sameBranch(const TransitionSample& first, const TransitionSample& second) {
    return first.changesLiquidFraction == second.changesLiquidFraction &&
           std::signbit(first.slopePascalsPerKelvin) == std::signbit(second.slopePascalsPerKelvin);
}

using Bracket = std::pair<TransitionSample, TransitionSample>;

void collectBrackets(const ComponentLaw& law, double temperature, bool includeSolids, double start,
                     std::span<const TransitionSample> lower, double end, std::span<const TransitionSample> upper,
                     unsigned remaining, std::vector<Bracket>& brackets) {
    // At a triple point, a coverage limit or a turning point, the neighboring lists can describe
    // different branches. Approach from each supported side instead of joining unrelated endpoints.
    if (!std::ranges::equal(lower, upper, sameBranch)) {
        if (remaining > 0) {
            const double pressure = std::midpoint(start, end);
            const auto middle = transitions(law, pressure, includeSolids);
            collectBrackets(law, temperature, includeSolids, start, lower, pressure, middle, remaining - 1, brackets);
            collectBrackets(law, temperature, includeSolids, pressure, middle, end, upper, remaining - 1, brackets);
        }
        return;
    }
    for (std::size_t index = 0; index < lower.size(); ++index) {
        if ((lower[index].temperatureKelvin < temperature) != (upper[index].temperatureKelvin < temperature)) {
            brackets.emplace_back(lower[index], upper[index]);
        }
    }
}

std::vector<Bracket> transitionBrackets(const ComponentLaw& law, double temperature, bool includeSolids) {
    constexpr int subdivisions = 64;
    constexpr int lowerSubdivisions = 40;
    constexpr unsigned branchRefinements = 12;
    std::vector<Bracket> brackets;
    // Where two transitions merge, unequal branch counts exclude the exact intersection
    // from ordinary brackets. Test that pressure separately under the original constraints.
    if (includeSolids && law.solidusIntersectionPascals) {
        for (const auto& boundary : transitions(law, *law.solidusIntersectionPascals, true)) {
            if (boundary.temperatureKelvin == temperature) {
                brackets.emplace_back(boundary, boundary);
            }
        }
    }
    double start = law.minimumPressurePascals;
    auto previous = transitions(law, start, includeSolids);
    for (int index = -lowerSubdivisions; index <= subdivisions; ++index) {
        const double end = index <= 0 ? std::ldexp(law.maximumPressurePascals / subdivisions, index - 1)
                                      : law.maximumPressurePascals * index / subdivisions;
        if (end <= start) {
            continue;
        }
        auto current = transitions(law, end, includeSolids);
        collectBrackets(law, temperature, includeSolids, start, previous, end, current, branchRefinements, brackets);
        start = end;
        previous = std::move(current);
    }
    return brackets;
}

std::optional<double> exactNeighbor(const ComponentLaw& law, MaterialRequest request, double pressure,
                                    double increment) {
    // At low pressure one temperature spacing corresponds to many representable pressures.
    // Probe both sides without widening coexistence in kelvin. See docs/hydrostatic-material.md.
    for (unsigned step = 0; step <= maximumNeighborSteps; ++step) {
        const double offset = step * increment;
        for (double candidate : {pressure - offset, pressure + offset}) {
            const auto range = law.temperatureRange(candidate, occupied);
            if (!range || !std::ranges::contains(range->transitionTemperaturesKelvin, request.temperatureKelvin)) {
                continue;
            }
            const auto phases = law.evaluate(candidate, request.temperatureKelvin, occupied);
            if (!phases || !phases->upper) {
                continue;
            }
            request.pressurePascals = candidate;
            const auto state = evaluateMaterialState(request);
            if (state || state.error().failure == ThermodynamicFailure::ambiguousState) {
                return candidate;
            }
            // Only a redundant energy can fail on the first rounded crossing but pass on its neighbor.
            if (!request.constraints.internalEnergyJoules || request.constraints.liquidMassFractions.empty()) {
                return {};
            }
        }
    }
    return {};
}

std::optional<double> solveBracket(const ComponentLaw& law, const MaterialRequest& request, TransitionSample lower,
                                   TransitionSample upper) {
    const double temperature = request.temperatureKelvin;
    const double temperatureSpacing = temperature - std::nextafter(temperature, 0.);
    for (unsigned iteration = 0; iteration < std::numeric_limits<double>::digits * 2; ++iteration) {
        const auto& current =
            std::abs(lower.temperatureKelvin - temperature) < std::abs(upper.temperatureKelvin - temperature) ? lower
                                                                                                              : upper;
        const double slope = current.slopePascalsPerKelvin;
        const double next = current.pressurePascals + (temperature - current.temperatureKelvin) * slope;
        const double pressureSpacing = current.pressurePascals - std::nextafter(current.pressurePascals, 0.);
        const double increment = std::max(pressureSpacing, temperatureSpacing * std::abs(slope) / 8);
        if (std::abs(next - current.pressurePascals) <= localSearchSteps * increment ||
            upper.pressurePascals - lower.pressurePascals <= increment) {
            // An energy outside the jump cannot resolve this branch. Ask S04 at the nearby
            // computed boundary before enumerating pressures with an exactly matching temperature.
            if (request.constraints.internalEnergyJoules && request.constraints.liquidMassFractions.empty()) {
                auto crossing = request;
                crossing.pressurePascals = current.pressurePascals;
                crossing.temperatureKelvin = current.temperatureKelvin;
                const auto check = evaluateMaterialState(crossing);
                if (!check && check.error().failure == ThermodynamicFailure::invalidInput) {
                    return {};
                }
            }
            if (auto match = exactNeighbor(law, request, next, increment)) {
                return match;
            }
            if (increment > pressureSpacing) {
                if (auto match = exactNeighbor(law, request, next, std::max(pressureSpacing, increment / 4))) {
                    return match;
                }
                if (increment > 4 * pressureSpacing) {
                    return exactNeighbor(law, request, next, pressureSpacing);
                }
            }
            return {};
        }
        const double pressure = next > lower.pressurePascals && next < upper.pressurePascals && iteration % 2 == 0
                                    ? next
                                    : std::midpoint(lower.pressurePascals, upper.pressurePascals);
        const auto candidates = transitions(law, pressure, !current.changesLiquidFraction);
        const auto middle = std::ranges::min_element(candidates, {}, [&](const auto& candidate) {
            return sameBranch(candidate, current) ? std::abs(candidate.temperatureKelvin - temperature)
                                                  : std::numeric_limits<double>::infinity();
        });
        if (middle == candidates.end() || !sameBranch(*middle, current)) {
            return {};
        }
        if ((middle->temperatureKelvin < temperature) == (lower.temperatureKelvin < temperature)) {
            lower = *middle;
        } else {
            upper = *middle;
        }
    }
    return {};
}
} // namespace

std::expected<ThermodynamicState, ThermodynamicError> constrainTransition(
    const MaterialRequest& request, std::span<const ComponentLaw> laws,
    std::expected<ThermodynamicState, ThermodynamicError> trial) {
    const auto fractions = request.constraints.liquidMassFractions;
    const bool energy = request.constraints.internalEnergyJoules.has_value();
    if (!(request.pressurePascals > 0 && std::isfinite(request.pressurePascals)) || (!energy && fractions.empty())) {
        return trial;
    }
    std::optional<ThermodynamicState> result;
    for (const auto& law : laws) {
        if (!std::ranges::any_of(request.components, [&](const auto& mass) {
                return mass.component == law.component && mass.kilograms > 0;
            })) {
            continue;
        }
        const auto fraction =
            std::ranges::find(fractions, law.component, &thermodynamics::LiquidMassFraction::component);
        if (!energy && (fraction == fractions.end() || !(fraction->fraction > 0 && fraction->fraction < 1))) {
            continue;
        }
        const bool includeSolids = energy && (fraction == fractions.end() || fraction->fraction == 0);
        const auto brackets = transitionBrackets(law, request.temperatureKelvin, includeSolids);
        for (const auto& [lower, upper] : brackets) {
            const auto match = solveBracket(law, request, lower, upper);
            if (!match) {
                continue;
            }
            auto constrained = request;
            constrained.pressurePascals = *match;
            auto state = evaluateMaterialState(constrained);
            if (!state) {
                return state;
            }
            if (result && result->pressurePascals != *match) {
                return std::unexpected(
                    ThermodynamicError{ThermodynamicFailure::ambiguousState,
                                       std::format("Constraints admit transitions at {} and {} Pa at {} K",
                                                   result->pressurePascals, *match, request.temperatureKelvin),
                                       {law.component}});
            }
            result = std::move(*state);
        }
    }
    if (!trial && result) {
        return std::move(*result);
    }
    return trial;
}
} // namespace derivean::simulation::hydrostatic
