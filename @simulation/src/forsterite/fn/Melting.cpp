#include "forsterite/fn/Melting.hpp"
#include "forsterite/constant/PostPerovskite.hpp"
#include <cmath>
#include <numeric>

namespace derivean::simulation::forsterite {
namespace {

// One mole of silicon remains in the liquid. Minimize the Gibbs energy with respect to the
// moles of MgO left as periclase. See docs/forsterite.md, "Incongruent melting".
constexpr double equalityJoulesPerMole = 1.e-8;
constexpr double gasConstantJoulesPerMoleKelvin = 8.31446261815324;
constexpr double separationSlopeJoulesPerMoleKelvin = 27.;
constexpr double interactionEnthalpyJoulesPerMole = -174000.;
constexpr double interactionEntropyJoulesPerMoleKelvin = 17.;
constexpr double liquidusScaleKelvin = 1540.;
constexpr double liquidusOffsetPascals = 9.4e9;

std::optional<double> residualPericlase(double initialDerivative, double thermalEnergy, double interaction) {
    if (initialDerivative >= 0.) {
        return 0.;
    }
    const auto derivative = [&](double amount) {
        const double remaining = 3. - amount;
        return initialDerivative + thermalEnergy * std::log1p(amount / (3. * (2. - amount))) -
               interaction * amount * (6. - amount) / (9. * remaining * remaining);
    };
    // This constrained minimum occurs for cold trial melts only. A winning state at that
    // endpoint requires silica-richer assemblages and must be rejected by the caller.
    if (derivative(1.) <= 0.) {
        return 1.;
    }
    double amount = 1.;
    for (int iteration = 0; iteration < 16; ++iteration) {
        const double remaining = 3. - amount;
        const double curvature =
            thermalEnergy / ((2. - amount) * remaining) - 2. * interaction / (remaining * remaining * remaining);
        const double step = derivative(amount) / curvature;
        // The derivative is increasing and convex, so Newton approaches the unique root from above.
        if (std::abs(step) <= 2.e-15 * amount) {
            return amount;
        }
        amount -= step;
        if (!(amount > 0. && amount <= 1.)) {
            return std::nullopt;
        }
    }
    return std::nullopt;
}

} // namespace

double periclaseLiquidus(double pressurePascals) {
    return 2523. + liquidusScaleKelvin * std::log1p((pressurePascals - 10.1e9) / 19.5e9);
}

std::optional<MolarState> melt(const Isobar& liquid, double pressurePascals, double temperatureKelvin) {
    auto state = heated(liquid, temperatureKelvin, 245.);
    const double separation =
        separationSlopeJoulesPerMoleKelvin * (temperatureKelvin - periclaseLiquidus(pressurePascals));
    const double thermalEnergy = gasConstantJoulesPerMoleKelvin * temperatureKelvin;
    const double interaction =
        interactionEnthalpyJoulesPerMole - temperatureKelvin * interactionEntropyJoulesPerMoleKelvin;
    const auto amount = residualPericlase(separation, thermalEnergy, interaction);
    if (!amount) {
        return std::nullopt;
    }
    if (*amount > 0.) {
        const double ideal = (2. - *amount) * std::log1p(-*amount / 2.) - (3. - *amount) * std::log1p(-*amount / 3.);
        const double excess = -*amount * *amount / (9. * (3. - *amount));
        // At the minimum the first derivative with respect to amount vanishes.
        state.gibbsJoulesPerMole += *amount * separation + thermalEnergy * ideal + interaction * excess;
        state.entropyJoulesPerMoleKelvin += -*amount * separationSlopeJoulesPerMoleKelvin -
                                            gasConstantJoulesPerMoleKelvin * ideal +
                                            interactionEntropyJoulesPerMoleKelvin * excess;
        state.volumeCubicMetersPerMole -= *amount * separationSlopeJoulesPerMoleKelvin * liquidusScaleKelvin /
                                          (pressurePascals + liquidusOffsetPascals);
        state.periclaseMoles = *amount;
    }
    return state;
}

std::size_t solidIndex(const SolidEnvelope& solids, double temperatureKelvin) {
    std::size_t index = 0;
    while (index + 1 < solids.count && temperatureKelvin > solids.startsKelvin[index + 1]) {
        ++index;
    }
    return index;
}

MolarState solid(const SolidEnvelope& solids, std::size_t index, double temperatureKelvin) {
    return heated(solids.branches[index], temperatureKelvin, 195.);
}

namespace {
// Follow the solid-solid line through the temperature domain of the melting calculation.
// The constrained cold trial melt may bracket the root but cannot be returned as an endpoint.
std::optional<double> locateIntersection() {
    const auto difference = [](double pressurePascals) -> std::optional<double> {
        const auto solids = solidEnvelope(pressurePascals);
        const double temperature = transitionKelvin(pressurePascals);
        const auto melting = melt(liquidIsobar(pressurePascals), pressurePascals, temperature);
        if (!melting || solids.count != 2 || solids.startsKelvin[1] != temperature) {
            return {};
        }
        return melting->gibbsJoulesPerMole - solid(solids, 0, temperature).gibbsJoulesPerMole;
    };
    double lower = transitionReferencePascals;
    double upper = transitionMaximumPascals;
    auto positive = difference(lower);
    auto negative = difference(upper);
    if (!positive || !negative || !(*positive > 0 && *negative < 0)) {
        return {};
    }
    while (std::nextafter(lower, upper) != upper) {
        const double pressure = std::midpoint(lower, upper);
        const auto residual = difference(pressure);
        if (!residual || !std::isfinite(*residual)) {
            return {};
        }
        if (*residual > 0) {
            lower = pressure;
            positive = residual;
        } else {
            upper = pressure;
            negative = residual;
        }
    }
    return *positive < -*negative ? lower : upper;
}

std::optional<double> resolveIntersection(const SolidEnvelope& solids, const Isobar& liquid, double pressurePascals) {
    const auto pressure = solidusIntersectionPascals();
    if (!pressure) {
        return {};
    }
    // Within Gibbs cancellation use dT/dp = Δv/Δs on the stable side. Re-evaluate the
    // actual potentials at that one pressure and temperature with the original budget.
    const double crossing = transitionKelvin(*pressure);
    const auto melting = melt(liquid, pressurePascals, crossing);
    const auto frozen = solid(solids, pressurePascals < *pressure ? 1 : 0, crossing);
    if (!melting || !(melting->entropyJoulesPerMoleKelvin > frozen.entropyJoulesPerMoleKelvin)) {
        return {};
    }
    const double slope = (melting->volumeCubicMetersPerMole - frozen.volumeCubicMetersPerMole) /
                         (melting->entropyJoulesPerMoleKelvin - frozen.entropyJoulesPerMoleKelvin);
    const double temperature = std::fma(slope, pressurePascals - *pressure, crossing);
    const auto actual = melt(liquid, pressurePascals, temperature);
    if (!actual || actual->periclaseMoles >= 1.) {
        return {};
    }
    const auto equal = [&](std::size_t index) {
        return std::abs(actual->gibbsJoulesPerMole - solid(solids, index, temperature).gibbsJoulesPerMole) <
               equalityJoulesPerMole;
    };
    if (!equal(solidIndex(solids, temperature)) || (pressurePascals == *pressure && !equal(1))) {
        return {};
    }
    return temperature;
}
} // namespace

std::optional<double> solidusIntersectionPascals() {
    static const auto pressure = locateIntersection();
    return pressure;
}

std::optional<double> solidus(const SolidEnvelope& solids, const Isobar& liquid, double pressurePascals) {
    if (pressurePascals == 0.) {
        return referenceTemperatureKelvin;
    }
    // All supported isobars bracket the condensed equality here, including when vaporization
    // preempts that equality. Only covered temperatures can leave the public law.
    double lower = referenceTemperatureKelvin;
    double upper = maximumTemperatureKelvin;
    double temperature = std::midpoint(lower, upper);
    for (int iteration = 0; iteration < 64; ++iteration) {
        const auto melting = melt(liquid, pressurePascals, temperature);
        if (!melting) {
            return std::nullopt;
        }
        const auto frozen = solid(solids, solidIndex(solids, temperature), temperature);
        const double difference = melting->gibbsJoulesPerMole - frozen.gibbsJoulesPerMole;
        const double entropy = melting->entropyJoulesPerMoleKelvin - frozen.entropyJoulesPerMoleKelvin;
        if (std::abs(difference) < equalityJoulesPerMole && entropy > 0. && melting->periclaseMoles < 1.) {
            if (pressurePascals >= transitionReferencePascals && pressurePascals <= transitionMaximumPascals &&
                solids.count == 2 && std::abs(temperature - solids.startsKelvin[1]) * entropy < 1.e-6) {
                return resolveIntersection(solids, liquid, pressurePascals);
            }
            return temperature;
        }
        if (difference > 0.) {
            lower = temperature;
        } else {
            upper = temperature;
        }
        const double proposed = entropy > 0. ? temperature + difference / entropy : lower;
        temperature = proposed > lower && proposed < upper ? proposed : std::midpoint(lower, upper);
    }
    return std::nullopt;
}
} // namespace derivean::simulation::forsterite
