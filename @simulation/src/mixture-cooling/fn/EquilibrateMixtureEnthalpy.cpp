#include "mixture-cooling/fn/EquilibrateMixtureEnthalpy.hpp"

#include "mixture-cooling/fn/BuildMixtureEnthalpyTable.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::mixtureCooling {

namespace {

struct WeightedEnthalpyKnot {
    double temperatureKelvin;
    double solidSideJoules;
    double liquidSideJoules;
};

[[nodiscard]] WeightedEnthalpyKnot weighKnot(const MixtureEnthalpyKnot& knot,
                                             std::span<const double> massesKilograms) noexcept {
    WeightedEnthalpyKnot weighted{knot.temperatureKelvin, 0.0, 0.0};
    for (std::size_t index = 0; index < massesKilograms.size(); ++index) {
        const double mass = massesKilograms[index];
        const auto& limits = knot.constituents[index];
        weighted.solidSideJoules += mass * limits.solidSideJoulesPerKilogram;
        weighted.liquidSideJoules += mass * limits.liquidSideJoulesPerKilogram;
    }
    return weighted;
}

[[nodiscard]] bool hasFiniteEnthalpy(const WeightedEnthalpyKnot& knot) noexcept {
    return std::isfinite(knot.solidSideJoules) && std::isfinite(knot.liquidSideJoules);
}

// At a plateau both endpoints retain zero slope. A regular knot belongs to the interval above it.
[[nodiscard]] bool atOrBelowKnot(double enthalpyJoules, const WeightedEnthalpyKnot& knot) noexcept {
    return enthalpyJoules < knot.liquidSideJoules ||
           (enthalpyJoules == knot.liquidSideJoules && knot.liquidSideJoules > knot.solidSideJoules);
}

} // namespace

std::optional<MixtureEquilibrium> equilibrateMixtureEnthalpy(const MixtureEnthalpyTable& table,
                                                             std::span<const double> massesKilograms,
                                                             double enthalpyJoules,
                                                             std::size_t upperKnotHint) noexcept {
    if (!std::isfinite(enthalpyJoules) || enthalpyJoules < 0.0 ||
        massesKilograms.size() != table.liquidSpecificHeats.size()) {
        return std::nullopt;
    }
    double liquidHeatCapacity = 0.0;
    for (std::size_t index = 0; index < massesKilograms.size(); ++index) {
        const double mass = massesKilograms[index];
        if (!std::isfinite(mass) || mass < 0.0) {
            return std::nullopt;
        }
        liquidHeatCapacity += mass * table.liquidSpecificHeats[index];
    }
    if (liquidHeatCapacity <= 0.0 || !std::isfinite(liquidHeatCapacity)) {
        return std::nullopt;
    }

    // The energy datum is the solid endpoint, including when a transition has no latent heat.
    const bool aboveReferenceEnthalpy = enthalpyJoules > 0.0;
    const WeightedEnthalpyKnot reference{table.referenceTemperatureKelvin, 0.0, 0.0};
    const auto& knots = table.knots;
    std::size_t upperIndex = std::min(upperKnotHint, knots.size());
    auto lower = reference;
    while (upperIndex > 0) {
        const auto previous = weighKnot(knots[upperIndex - 1], massesKilograms);
        if (!hasFiniteEnthalpy(previous)) {
            return std::nullopt;
        }
        if (!atOrBelowKnot(enthalpyJoules, previous)) {
            lower = previous;
            break;
        }
        --upperIndex;
    }
    for (; upperIndex < knots.size(); ++upperIndex) {
        const auto upper = weighKnot(knots[upperIndex], massesKilograms);
        if (!hasFiniteEnthalpy(upper)) {
            return std::nullopt;
        }
        if (atOrBelowKnot(enthalpyJoules, upper)) {
            if (upper.liquidSideJoules > upper.solidSideJoules && enthalpyJoules >= upper.solidSideJoules) {
                const double meltFraction =
                    (enthalpyJoules - upper.solidSideJoules) / (upper.liquidSideJoules - upper.solidSideJoules);
                return MixtureEquilibrium{upper.temperatureKelvin, meltFraction, 0.0, upperIndex};
            }
            const double enthalpySpan = upper.solidSideJoules - lower.liquidSideJoules;
            const double progress = (enthalpyJoules - lower.liquidSideJoules) / enthalpySpan;
            const double temperature = std::lerp(lower.temperatureKelvin, upper.temperatureKelvin, progress);
            return MixtureEquilibrium{temperature,
                                      aboveReferenceEnthalpy && temperature == lower.temperatureKelvin ? 1.0 : 0.0,
                                      (upper.temperatureKelvin - lower.temperatureKelvin) / enthalpySpan, upperIndex};
        }
        lower = upper;
    }

    const double temperature = lower.temperatureKelvin + (enthalpyJoules - lower.liquidSideJoules) / liquidHeatCapacity;
    if (!std::isfinite(temperature)) {
        return std::nullopt;
    }
    return MixtureEquilibrium{temperature, aboveReferenceEnthalpy ? 1.0 : 0.0, 1.0 / liquidHeatCapacity, upperIndex};
}

std::optional<MixtureEquilibrium> equilibrateMixtureEnthalpy(std::span<const MixtureConstituent> constituents,
                                                             double referenceTemperatureKelvin, double enthalpyJoules) {
    std::vector<materialEnthalpy::MaterialEnthalpyProperties> materials;
    std::vector<double> masses;
    materials.reserve(constituents.size());
    masses.reserve(constituents.size());
    for (const auto& constituent : constituents) {
        materials.push_back(constituent.enthalpy);
        masses.push_back(constituent.massKilograms);
    }
    const auto table = buildMixtureEnthalpyTable(materials, referenceTemperatureKelvin);
    return table ? equilibrateMixtureEnthalpy(*table, masses, enthalpyJoules) : std::nullopt;
}

} // namespace derivean::simulation::mixtureCooling
