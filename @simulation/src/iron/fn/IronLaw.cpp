#include "iron/constant/Parameters.hpp"
#include "iron/fn/Domain.hpp"
#include "iron/fn/MolarState.hpp"
#include "iron/schema/Transition.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <numeric>
#include <utility>

namespace derivean::simulation::iron {
namespace {
using thermodynamics::ComponentEquilibrium;
using thermodynamics::EvaluationPurpose;
using thermodynamics::PhaseProperties;
using thermodynamics::TemperatureRange;
using thermodynamics::ThermodynamicError;
using thermodynamics::ThermodynamicFailure;

// Connected stability fields only. These intersections follow from the potentials in docs/iron.md.
// Carry both incident transitions at a triple point so that evaluation can reject a three-way tie.
constexpr double cubicMeltingIntersectionPascals = 5.360282531469134e9;
constexpr double solidIntersectionPascals = 7.345338843342637e9;
constexpr double coldIntersectionPascals = 15.740547987196492e9;
constexpr double hexagonalMeltingIntersectionPascals = 79.68363932458019e9;
constexpr double gibbsToleranceJoulesPerMole = 2.e-8;

// The nearest third branch can fall within the Gibbs tolerance on either side of a triple point.
// Reject an unresolved crossing consistently even when an incident arc ends within this uncertainty.
std::optional<double> unresolvedIntersection(double pressurePascals) {
    constexpr double resolutionPascals = 2.;
    if (std::abs(pressurePascals - cubicMeltingIntersectionPascals) <= resolutionPascals) {
        return 2001.328160071232;
    }
    if (std::abs(pressurePascals - solidIntersectionPascals) <= resolutionPascals) {
        return 830.0449904259013;
    }
    if (std::abs(pressurePascals - hexagonalMeltingIntersectionPascals) <= resolutionPascals) {
        return 3197.847146977273;
    }
    return {};
}

constexpr double intersectionResolutionKelvin = 1.e-6;
constexpr auto triplePointReason = "three coexisting phases require more than two endpoints";

constexpr Transition coldCubic{bodyCentered, faceCentered, 298.15, 1300.};
constexpr Transition hotCubic{faceCentered, bodyCentered, 1300., 2200.};
constexpr Transition coldHexagonal{bodyCentered, hexagonal, 298.15, 900.};
constexpr Transition hotHexagonal{hexagonal, faceCentered, 700., 3300.};
constexpr Transition bodyCenteredFusion{bodyCentered, liquid, 1700., 2200.};
constexpr Transition faceCenteredFusion{faceCentered, liquid, 1700., 3300.};
constexpr Transition hexagonalFusion{hexagonal, liquid, 3000., 4500.};

std::array<const Transition*, 3> transitions(double pressurePascals) {
    if (pressurePascals <= cubicMeltingIntersectionPascals) {
        return {&coldCubic, &hotCubic, &bodyCenteredFusion};
    }
    if (pressurePascals < solidIntersectionPascals) {
        return {&coldCubic, &faceCenteredFusion};
    }
    if (pressurePascals <= coldIntersectionPascals) {
        return {&coldHexagonal, &hotHexagonal, &faceCenteredFusion};
    }
    if (pressurePascals <= hexagonalMeltingIntersectionPascals) {
        return {&hotHexagonal, &faceCenteredFusion};
    }
    return {&hexagonalFusion};
}

// Solve G(upper) - G(lower) = 0 on the indicated arc, using dG/dT = -S.
// Brackets select different crossings of the same two cubic branches.
std::optional<double> crossing(const Transition& transition, double pressurePascals) {
    double lower = transition.minimumKelvin;
    double upper = transition.maximumKelvin;
    double temperature = std::midpoint(lower, upper);
    for (int iteration = 0; iteration < 56; ++iteration) {
        const auto first = molarState(transition.lower, pressurePascals, temperature);
        const auto second = molarState(transition.upper, pressurePascals, temperature);
        if (!first || !second) {
            return {};
        }
        const double difference = second->gibbsEnergyJoules - first->gibbsEnergyJoules;
        const double entropyChange = second->entropyJoulesPerKelvin - first->entropyJoulesPerKelvin;
        if (std::abs(difference) <= 1.e-9 && entropyChange > 0.) {
            return temperature;
        }
        if (difference > 0.) {
            lower = temperature;
        } else {
            upper = temperature;
        }
        const double candidate = entropyChange > 0. ? temperature + difference / entropyChange : lower;
        temperature = candidate > lower && candidate < upper ? candidate : std::midpoint(lower, upper);
    }
    return {};
}

std::expected<TemperatureRange, ThermodynamicError> temperatureRange(double pressurePascals,
                                                                     EvaluationPurpose purpose) {
    const auto maximum = upperTemperature(pressurePascals, purpose);
    if (!maximum) {
        return std::unexpected(maximum.error());
    }
    const auto intersection = unresolvedIntersection(pressurePascals);
    TemperatureRange range{minimumTemperatureKelvin, *maximum};
    auto& boundaries = range.transitionTemperaturesKelvin;
    for (const auto* transition : transitions(pressurePascals)) {
        if (!transition || transition->minimumKelvin > *maximum) {
            break;
        }
        const auto temperature = crossing(*transition, pressurePascals);
        if (!temperature) {
            return error(ThermodynamicFailure::numericalFailure, "Gibbs crossing did not converge in branch interval",
                         pressurePascals, transition->minimumKelvin);
        }
        if (*temperature > *maximum) {
            break;
        }
        if (intersection && std::abs(*temperature - *intersection) <= intersectionResolutionKelvin) {
            continue;
        }
        if (!boundaries.empty() && *temperature - boundaries.back() <= 1.e-8) {
            return error(ThermodynamicFailure::unsupportedState, triplePointReason, pressurePascals, *temperature);
        }
        boundaries.push_back(*temperature);
    }
    if (intersection) {
        // Put both supported limits in the ordered search. No interior trial can cross the gap
        // because evaluate rejects every representable temperature strictly between them.
        for (const double offset : {-intersectionResolutionKelvin, intersectionResolutionKelvin}) {
            double limit = *intersection + offset;
            if (std::abs(limit - *intersection) <= intersectionResolutionKelvin) {
                limit = std::nextafter(limit, limit + offset);
            }
            boundaries.insert(std::ranges::lower_bound(boundaries, limit), limit);
        }
    }
    return range;
}

PhaseProperties properties(const Branch& branch, const MolarState& state, double pressure, double temperature) {
    const double energy =
        state.gibbsEnergyJoules + temperature * state.entropyJoulesPerKelvin - pressure * state.volumeCubicMeters;
    const double volume = state.volumeCubicMeters / molarMassKilograms;
    const bool molten = branch.phase == Phase::liquid;
    return {molten ? 1. : 0., molten ? 0. : volume, molten ? volume : 0., energy / molarMassKilograms,
            state.entropyJoulesPerKelvin / molarMassKilograms};
}

std::expected<ComponentEquilibrium, ThermodynamicError> evaluate(double pressurePascals, double temperatureKelvin,
                                                                 EvaluationPurpose purpose) {
    if (!std::isfinite(temperatureKelvin) || temperatureKelvin <= 0.) {
        return error(ThermodynamicFailure::invalidInput, "expected positive finite temperature", pressurePascals,
                     temperatureKelvin);
    }
    const auto maximum = upperTemperature(pressurePascals, purpose);
    if (!maximum) {
        auto failure = maximum.error();
        failure.reason += std::format(" (requested {} K)", temperatureKelvin);
        return std::unexpected(std::move(failure));
    }
    if (temperatureKelvin < minimumTemperatureKelvin || temperatureKelvin > *maximum) {
        return error(ThermodynamicFailure::unsupportedState,
                     temperatureKelvin > *maximum && *maximum < 2500. ? "above vapor saturation temperature"
                                                                      : "outside condensed temperature coverage",
                     pressurePascals, temperatureKelvin);
    }

    if (const auto intersection = unresolvedIntersection(pressurePascals);
        intersection && std::abs(*intersection - temperatureKelvin) <= intersectionResolutionKelvin) {
        return error(ThermodynamicFailure::unsupportedState, triplePointReason, pressurePascals, temperatureKelvin);
    }
    const auto sequence = transitions(pressurePascals);
    const auto* initial = &sequence.front()->lower;
    std::array<const Branch*, 4> branches{initial};
    std::size_t count = 1;
    for (const auto* transition : sequence) {
        if (transition && &transition->upper != initial) {
            branches[count++] = &transition->upper;
        }
    }

    const Branch* stable = nullptr;
    const Branch* other = nullptr;
    MolarState minimum{};
    MolarState alternative{};
    for (std::size_t index = 0; index < count; ++index) {
        const auto& branch = *branches[index];
        const auto state = molarState(branch, pressurePascals, temperatureKelvin);
        if (!state) {
            return error(ThermodynamicFailure::numericalFailure, "stable volume root not found", pressurePascals,
                         temperatureKelvin);
        }
        if (!stable || state->gibbsEnergyJoules < minimum.gibbsEnergyJoules) {
            other = stable;
            alternative = minimum;
            stable = &branch;
            minimum = *state;
        } else if (!other || state->gibbsEnergyJoules < alternative.gibbsEnergyJoules) {
            other = &branch;
            alternative = *state;
        }
    }

    auto first = properties(*stable, minimum, pressurePascals, temperatureKelvin);
    if (!other || alternative.gibbsEnergyJoules - minimum.gibbsEnergyJoules > gibbsToleranceJoulesPerMole) {
        return ComponentEquilibrium{first};
    }
    // Cancellation in G cannot order adjacent binary64 temperatures. Reuse the exact crossing
    // listed by temperatureRange, including which of the two cubic crossings is active.
    auto second = properties(*other, alternative, pressurePascals, temperatureKelvin);
    if (first.specificEntropyJoulesPerKilogramKelvin > second.specificEntropyJoulesPerKilogramKelvin) {
        std::swap(first, second);
        std::swap(stable, other);
    }
    for (const auto* transition : sequence) {
        if (!transition || &transition->lower != stable || &transition->upper != other) {
            continue;
        }
        const auto boundary = crossing(*transition, pressurePascals);
        if (!boundary) {
            break;
        }
        if (temperatureKelvin == *boundary) {
            return ComponentEquilibrium{first, second};
        }
        return ComponentEquilibrium{temperatureKelvin < *boundary ? first : second};
    }
    return error(ThermodynamicFailure::numericalFailure, "unresolved Gibbs crossing", pressurePascals,
                 temperatureKelvin);
}
} // namespace
} // namespace derivean::simulation::iron

namespace derivean::simulation::thermodynamics {
ComponentLaw ironLaw() {
    return {ironComponent, iron::minimumPressurePascals(), iron::maximumPressurePascals, 0., iron::temperatureRange,
            iron::evaluate};
}
} // namespace derivean::simulation::thermodynamics
