#include "initial-reference/Point.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <utility>

namespace derivean::simulation::test::initialReference {
namespace {
using thermodynamics::ComponentEquilibrium;
using thermodynamics::EvaluationPurpose;
using thermodynamics::PhaseProperties;

template <class Value> Value checked(std::expected<Value, thermodynamics::ThermodynamicError> result) {
    if (!result) {
        throw std::runtime_error(result.error().reason);
    }
    return std::move(*result);
}

PhaseProperties interpolate(const ComponentEquilibrium& component, double share) {
    if (!component.upper) {
        return component.lower;
    }
    const auto blend = [&](double PhaseProperties::* field) {
        return std::lerp(component.lower.*field, (*component.upper).*field, share);
    };
    return {blend(&PhaseProperties::liquidMassFraction), blend(&PhaseProperties::solidVolumeCubicMetersPerKilogram),
            blend(&PhaseProperties::liquidVolumeCubicMetersPerKilogram),
            blend(&PhaseProperties::specificInternalEnergyJoulesPerKilogram),
            blend(&PhaseProperties::specificEntropyJoulesPerKilogramKelvin)};
}

double volume(const PhaseProperties& phase) {
    return phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram;
}
} // namespace

Isentrope referenceIsentrope(initialPlanet::Parameters parameters) {
    const auto atZero = [&](const thermodynamics::ComponentLaw& law) {
        const auto component =
            checked(law.evaluate(0., parameters.potentialTemperatureKelvin, EvaluationPurpose::condensedReference));
        if (component.upper) {
            throw std::runtime_error(std::format("Component {} ambiguous at 0 Pa, {} K", law.component,
                                                 parameters.potentialTemperatureKelvin));
        }
        return component.lower.specificEntropyJoulesPerKilogramKelvin;
    };
    const double iron = parameters.ironMassFraction;
    const double silicate = parameters.silicateMassFraction;
    if (!(iron > 0 && silicate > 0 && iron + silicate == 1)) {
        throw std::runtime_error(std::format("Expected a binary mixture, got {} Fe and {} Mg2SiO4", iron, silicate));
    }
    return {iron, silicate,
            iron * atZero(thermodynamics::ironLaw()) + silicate * atZero(thermodynamics::forsteriteLaw())};
}

// These paths meet the vapor guard in a unique liquid mixture. Locate the first accessible entropy directly.
double surfacePressureLimit(Isentrope isentrope) {
    constexpr auto purpose = EvaluationPurpose::occupiedVolume;
    const auto iron = thermodynamics::ironLaw();
    const auto silicate = thermodynamics::forsteriteLaw();
    const auto covered = [&](double pressure) {
        const auto temperature =
            std::min(checked(iron.temperatureRange(pressure, purpose)).maximumTemperatureKelvin,
                     checked(silicate.temperatureRange(pressure, purpose)).maximumTemperatureKelvin);
        const auto entropy = [&](const thermodynamics::ComponentLaw& law) {
            const auto state = checked(law.evaluate(pressure, temperature, purpose));
            if (state.upper || state.lower.liquidMassFraction != 1) {
                throw std::runtime_error(std::format("Unexpected phase at {} Pa and {} K", pressure, temperature));
            }
            return state.lower.specificEntropyJoulesPerKilogramKelvin;
        };
        return isentrope.ironMassFraction * entropy(iron) + isentrope.silicateMassFraction * entropy(silicate) >=
               isentrope.specificEntropyJoulesPerKilogramKelvin;
    };
    double lower = 1000;
    double upper = 5000;
    if (covered(lower) || !covered(upper)) {
        throw std::runtime_error("Vapor screen outside the 1000 to 5000 Pa test bracket");
    }
    while (upper - lower > 1.e-6) {
        const double trial = std::midpoint(lower, upper);
        if (covered(trial)) {
            upper = trial;
        } else {
            lower = trial;
        }
    }
    return upper;
}

Point occupiedPoint(Isentrope isentrope, double pressurePascals) {
    constexpr auto purpose = EvaluationPurpose::occupiedVolume;
    const auto metal = thermodynamics::ironLaw();
    const auto rock = thermodynamics::forsteriteLaw();
    const auto metalRange = checked(metal.temperatureRange(pressurePascals, purpose));
    const auto rockRange = checked(rock.temperatureRange(pressurePascals, purpose));
    double lower = std::max(metalRange.minimumTemperatureKelvin, rockRange.minimumTemperatureKelvin);
    double upper = std::min(metalRange.maximumTemperatureKelvin, rockRange.maximumTemperatureKelvin);
    const auto target = isentrope.specificEntropyJoulesPerKilogramKelvin;
    const auto ironMass = isentrope.ironMassFraction;
    const auto silicateMass = isentrope.silicateMassFraction;
    const auto entropy = [&](const PhaseProperties& iron, const PhaseProperties& silicate) {
        return ironMass * iron.specificEntropyJoulesPerKilogramKelvin +
               silicateMass * silicate.specificEntropyJoulesPerKilogramKelvin;
    };

    // Benjelloun (2026), (22)-(24), (41)-(43). Split only at an actual pair of S04 endpoints.
    const double minimum = lower;
    const double maximum = upper;
    const auto probe = [&](double temperature, bool interior = false) -> std::optional<Point> {
        const auto first = checked(metal.evaluate(pressurePascals, temperature, purpose));
        const auto second = checked(rock.evaluate(pressurePascals, temperature, purpose));
        const auto cold = entropy(first.lower, second.lower);
        const auto hot = entropy(first.upper.value_or(first.lower), second.upper.value_or(second.lower));
        if (hot < cold || !(minimum < maximum)) {
            throw std::runtime_error(std::format("Invalid isobar at {} Pa, {} K", pressurePascals, temperature));
        }
        const bool continuousRoot = interior && !first.upper && !second.upper && std::abs(target - cold) < 1.e-10;
        if (!continuousRoot && (target < cold || target > hot)) {
            if ((target < cold && temperature == minimum) || (target > hot && temperature == maximum)) {
                throw std::runtime_error(std::format("Uncovered {} J/(kg K) at {} Pa, {} K endpoint gives [{}, {}]",
                                                     target, pressurePascals, temperature, cold, hot));
            }
            if (target < cold) {
                upper = temperature;
            } else {
                lower = temperature;
            }
            return {};
        }
        if ((first.upper && second.upper) || ((first.upper || second.upper) && !(hot > cold)) ||
            ((first.intermediateSolid || second.intermediateSolid) && target > cold && target < hot)) {
            throw std::runtime_error(
                std::format("Underdetermined phase shares at {} Pa, {} K", pressurePascals, temperature));
        }
        const double share = hot > cold ? (target - cold) / (hot - cold) : 0.;
        const auto iron = interpolate(first, share);
        const auto silicate = interpolate(second, share);
        const auto actual = entropy(iron, silicate);
        if (!(std::abs(actual - target) < 1.e-9)) {
            throw std::runtime_error(std::format("At {} Pa and {} K, expected {} J/(kg K), got {}", pressurePascals,
                                                 temperature, target, actual));
        }
        return Point{temperature,
                     ironMass * volume(iron) + silicateMass * volume(silicate),
                     ironMass * iron.specificInternalEnergyJoulesPerKilogram +
                         silicateMass * silicate.specificInternalEnergyJoulesPerKilogram,
                     iron,
                     silicate,
                     second.upper.has_value()};
    };

    for (const double bound : {minimum, maximum}) {
        if (auto result = probe(bound)) {
            return *result;
        }
    }
    for (const auto* range : {&metalRange, &rockRange}) {
        for (const double boundary : range->transitionTemperaturesKelvin) {
            if (boundary >= lower && boundary <= upper) {
                if (auto result = probe(boundary)) {
                    return *result;
                }
            }
        }
    }
    for (int iteration = 0; iteration < 48 && lower < upper; ++iteration) {
        const auto middle = std::midpoint(lower, upper);
        if (auto result = probe(middle, true)) {
            return *result;
        }
    }
    throw std::runtime_error(
        std::format("No solution for {} J/(kg K) at {} Pa in [{}, {}] K", target, pressurePascals, lower, upper));
}
} // namespace derivean::simulation::test::initialReference
