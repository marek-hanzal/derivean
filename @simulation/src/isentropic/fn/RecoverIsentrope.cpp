#include "isentropic/fn/RecoverIsentrope.hpp"
#include "isentropic/fn/EntropySection.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "isentropic/fn/LocalEntropy.hpp"
#include "mixture/fn/PressureTrial.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <array>
#include <format>
#include <numeric>

namespace derivean::simulation::thermodynamics {
namespace {
using mixture::Result;
using enum ThermodynamicFailure;

double increment(double pressure) {
    return std::max(10000., pressure * 1.e-6);
}

// Benjelloun (2026), Table 1 and equation 49. At fixed mass and entropy
// K = -V dp/dV. Choose the stiffer supported side at a kink.
Result<double> bulkModulus(const ThermodynamicState& state, const auto& evaluate) {
    double maximum = 0;
    for (double sign : {-1., 1.}) {
        const double displaced = state.pressurePascals + sign * increment(state.pressurePascals);
        if (displaced < 0) {
            continue;
        }
        const auto other = evaluate(displaced, &state);
        if (!other) {
            if (other.error().failure == unsupportedState) {
                continue;
            }
            return std::unexpected(other.error());
        }
        const double modulus = (other->pressurePascals - state.pressurePascals) *
                               (state.volumeCubicMeters / (state.volumeCubicMeters - other->volumeCubicMeters));
        if (!(modulus > 0) || !std::isfinite(modulus)) {
            return std::unexpected(
                ThermodynamicError{numericalFailure, std::format("Isentropic modulus {} Pa between {} and {} Pa",
                                                                 modulus, state.pressurePascals, displaced)});
        }
        maximum = std::max(maximum, modulus);
    }
    if (maximum == 0) {
        return std::unexpected(ThermodynamicError{unsupportedState, "No supported side for the isentropic modulus"});
    }
    return maximum;
}

// A rounded three-state section can be too narrow to resolve its phase
// shares. Resume only on the unique side indicated by both regular neighbours.
// A target indistinguishable from the section still requires a phase split.
Result<ThermodynamicState> intersectionTrial(const mixture::Composition& composition,
                                             std::span<const world::ComponentMass> components,
                                             std::span<const ComponentLaw> laws, double pressure, double volume,
                                             double entropy) {
    auto section = isentropic::entropySection(composition, pressure, entropy, volume);
    if (section || section.error().failure != ambiguousState) {
        return section;
    }
    auto left = evaluateAtPressureAndEntropy(components, laws,
                                             std::nextafter(pressure, composition.minimumPressurePascals), entropy);
    auto right = evaluateAtPressureAndEntropy(components, laws,
                                              std::nextafter(pressure, composition.maximumPressurePascals), entropy);
    if (left && right) {
        const double tolerance = mixture::volumeTolerance({volume, 0.});
        if (volume - std::max(left->volumeCubicMeters, right->volumeCubicMeters) > tolerance) {
            return left;
        }
        if (std::min(left->volumeCubicMeters, right->volumeCubicMeters) - volume > tolerance) {
            return right;
        }
    }
    return section;
}

Result<IsentropicVolume> solveVolume(const mixture::Composition& composition,
                                     std::span<const world::ComponentMass> components,
                                     std::span<const ComponentLaw> laws, double volume, double entropy, double hint) {
    double lower = composition.minimumPressurePascals;
    double upper = composition.maximumPressurePascals;
    const auto intersection = composition.constituents.back().law->solidusIntersectionPascals;
    const auto evaluate = [&](double pressure,
                              const ThermodynamicState* previous = nullptr) -> Result<ThermodynamicState> {
        if (previous && pressure != intersection && pressure >= composition.minimumPressurePascals &&
            pressure <= composition.maximumPressurePascals) {
            const auto& law = *composition.constituents.back().law;
            const auto phases = law.evaluate(previous->pressurePascals, previous->temperatureKelvin, previous->purpose);
            if (phases) {
                const auto local = isentropic::localEntropy(composition, pressure, entropy, previous->temperatureKelvin,
                                                            phases->upper.has_value());
                if (local) {
                    return mixture::reportState(composition, pressure, local->temperatureKelvin, local->equilibria,
                                                local->balance, EvaluationPurpose::occupiedVolume);
                }
            }
        }
        auto state = evaluateAtPressureAndEntropy(components, laws, pressure, entropy);
        if (!state && state.error().failure == ambiguousState && pressure == intersection) {
            return intersectionTrial(composition, components, laws, pressure, volume, entropy);
        }
        return state;
    };
    double pressure = std::clamp(hint, lower, upper);
    auto state = evaluate(pressure);
    // A pressure hint carries no material constraint. Locate a covered start when
    // the proposed pressure is below the occupied domain or above a thermal limit.
    for (unsigned divisions = 1; !state && divisions <= 32; divisions *= 2) {
        for (unsigned offset = divisions == 1 ? 0 : 1; !state && offset <= divisions;
             offset += divisions == 1 ? 1 : 2) {
            if (state.error().failure != unsupportedState) {
                return std::unexpected(state.error());
            }
            pressure = std::lerp(lower, upper, static_cast<double>(offset) / divisions);
            state = evaluate(pressure);
        }
    }
    if (!state) {
        return std::unexpected(state.error());
    }
    std::optional<double> previousPressure;
    double previousResidual = 0;
    bool coveredLower = false;
    bool coveredUpper = false;
    bool triedMinimum = false;
    bool triedMaximum = false;
    for (unsigned iteration = 0; iteration < 256; ++iteration) {
        triedMinimum |= pressure == composition.minimumPressurePascals;
        triedMaximum |= pressure == composition.maximumPressurePascals;
        double next;
        if (!state) {
            if (state.error().failure != unsupportedState || (coveredLower && coveredUpper)) {
                return std::unexpected(state.error());
            }
            (coveredLower ? upper : lower) = pressure;
            next = std::midpoint(lower, upper);
        } else {
            pressure = state->pressurePascals;
            const double residual = state->volumeCubicMeters - volume;
            if (std::abs(residual) <= mixture::volumeTolerance({volume, 0.}) / 4) {
                // In the interior of a three-state section the volume changes at
                // fixed pressure by redistribution of the equilibrium phase masses.
                if (pressure == intersection && !evaluateAtPressureAndEntropy(components, laws, pressure, entropy)) {
                    return IsentropicVolume{pressure, state->internalEnergyJoules, 0.};
                }
                const auto modulus = bulkModulus(*state, evaluate);
                if (!modulus) {
                    return std::unexpected(modulus.error());
                }
                return IsentropicVolume{pressure, state->internalEnergyJoules, *modulus};
            }
            if (residual > 0) {
                lower = pressure;
                coveredLower = true;
            } else {
                upper = pressure;
                coveredUpper = true;
            }
            // Secant steps accelerate nearby volumes. Force periodic bisection,
            // including across a phase change (Brent 1971, sections 2–3).
            next = pressure + std::copysign(increment(pressure), residual);
            if (previousPressure) {
                const double slope = (residual - previousResidual) / (pressure - *previousPressure);
                next = slope < 0 ? pressure - residual / slope : std::midpoint(lower, upper);
            }
            previousPressure = pressure;
            previousResidual = residual;
            if (iteration % 4 == 3) {
                next = std::midpoint(lower, upper);
            } else if (!(next > lower && next < upper)) {
                // Check the physical limit once before bisecting toward it.
                // A rejected endpoint still leaves its covered side searchable.
                if (residual < 0 && !triedMinimum && lower == composition.minimumPressurePascals) {
                    next = lower;
                } else if (residual > 0 && !triedMaximum && upper == composition.maximumPressurePascals) {
                    next = upper;
                } else {
                    next = std::midpoint(lower, upper);
                }
            }
        }
        if (intersection && ((pressure < *intersection && next > *intersection) ||
                             (pressure > *intersection && next < *intersection))) {
            next = *intersection;
        }
        if (next == pressure || (next <= lower && coveredLower) || (next >= upper && coveredUpper)) {
            break;
        }
        pressure = next;
        state = evaluate(pressure, state ? &*state : nullptr);
    }
    return std::unexpected(
        ThermodynamicError{coveredLower && coveredUpper ? numericalFailure : unsupportedState,
                           std::format("Unresolved isentropic volume {} m³ at {} J/(kg K) in [{}, {}] Pa", volume,
                                       entropy, lower, upper)});
}
} // namespace

Result<IsentropicVolume> recoverIsentrope(std::span<const world::ComponentMass> components, double volumeCubicMeters,
                                          double specificEntropyJoulesPerKilogramKelvin, double trialPressurePascals) {
    if (!(volumeCubicMeters > 0) || !std::isfinite(volumeCubicMeters) ||
        !std::isfinite(specificEntropyJoulesPerKilogramKelvin) || !std::isfinite(trialPressurePascals)) {
        return std::unexpected(ThermodynamicError{
            invalidInput, std::format("Invalid isentrope inputs {} m³, {} J/(kg K), trial {} Pa", volumeCubicMeters,
                                      specificEntropyJoulesPerKilogramKelvin, trialPressurePascals)});
    }
    const std::array laws{ironLaw(), forsteriteLaw()};
    const auto composition = mixture::bindComposition(components, laws);
    if (!composition) {
        return std::unexpected(composition.error());
    }
    return solveVolume(*composition, components, laws, volumeCubicMeters, specificEntropyJoulesPerKilogramKelvin,
                       trialPressurePascals);
}
} // namespace derivean::simulation::thermodynamics
