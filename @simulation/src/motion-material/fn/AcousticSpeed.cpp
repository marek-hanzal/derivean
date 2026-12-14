#include "isentropic/fn/EntropyResolution.hpp"
#include "isentropic/fn/Isentropic.hpp"
#include "motion-material/fn/MaterialEquilibrium.hpp"
#include "motion-material/fn/MaterialTrial.hpp"
#include <format>

namespace derivean::simulation::motion {
namespace {
using namespace thermodynamics;
using namespace thermodynamics::mixture;

// Near a regular solution, solve the S04 entropy equation locally at the
// displaced pressure. An unresolved jump or missing branch uses the full solve.
std::optional<double> localDensity(const Composition& composition, const ThermodynamicState& state, double pressure,
                                   bool onSolidus) {
    const double entropy = state.specificEntropyJoulesPerKilogramKelvin;
    const auto resolved = [&](const Balance& balance) {
        const double actual = balance.entropyJoulesPerKelvin / composition.kilograms;
        return std::abs(actual - entropy) <= isentropic::entropyTolerance(actual, entropy);
    };
    if (onSolidus) {
        auto trial = meltingTrial(composition, pressure);
        if (!trial) {
            return {};
        }
        const auto upper = sumContributions(composition, trial->equilibria, true);
        if (!upper) {
            return {};
        }
        const double lowerEntropy = trial->balance.entropyJoulesPerKelvin / composition.kilograms;
        const double upperEntropy = upper->entropyJoulesPerKelvin / composition.kilograms;
        if (!(upperEntropy > lowerEntropy && entropy >= lowerEntropy && entropy <= upperEntropy)) {
            return {};
        }
        selectShare(trial->equilibria.back(), (entropy - lowerEntropy) / (upperEntropy - lowerEntropy));
        const auto balance = sumContributions(composition, trial->equilibria);
        if (!balance || !resolved(*balance)) {
            return {};
        }
        return composition.kilograms / balance->volumeCubicMeters;
    }

    double temperature = state.temperatureKelvin;
    double previousTemperature = temperature;
    double previousError = 0.;
    for (unsigned iteration = 0; iteration < 5; ++iteration) {
        const auto trial = materialTrial(composition, pressure, temperature);
        if (!trial || std::ranges::any_of(trial->equilibria, [](const auto& equilibrium) {
                return equilibrium.upper.has_value();
            })) {
            return {};
        }
        if (resolved(trial->balance)) {
            return composition.kilograms / trial->balance.volumeCubicMeters;
        }
        const double error = trial->balance.entropyJoulesPerKelvin / composition.kilograms - entropy;
        double increment = .01;
        if (iteration != 0) {
            const double slope = (error - previousError) / (temperature - previousTemperature);
            if (!(slope > 0) || !std::isfinite(slope)) {
                return {};
            }
            increment = -error / slope;
        }
        previousTemperature = temperature;
        previousError = error;
        temperature += increment;
    }
    return {};
}
} // namespace

thermodynamics::mixture::Result<double> acousticSpeed(std::span<const world::ComponentMass> components,
                                                      std::span<const thermodynamics::ComponentLaw> laws,
                                                      const thermodynamics::mixture::Composition& composition,
                                                      const thermodynamics::ThermodynamicState& state) {
    using namespace thermodynamics;
    const double pressure = state.pressurePascals;
    const auto& lastLaw = *composition.constituents.back().law;
    const auto equilibrium = lastLaw.evaluate(pressure, state.temperatureKelvin, EvaluationPurpose::occupiedVolume);
    if (!equilibrium) {
        return std::unexpected(equilibrium.error());
    }
    const bool melting = equilibrium->upper.has_value();
    // Benjelloun (2026), equations 49 and 56–60. Probe both directions at
    // fixed mixture entropy. Compare adjacent intervals separately, including
    // the outgoing slopes on either side of an invariant three-phase point.
    const double increment = std::max(10000., pressure * 1.e-6);
    double maximumSquaredSpeed = 0.;
    for (double step : {-increment, increment}) {
        double previousPressure = pressure;
        double previousDensity = state.densityKilogramsPerCubicMeter;
        for (int distance = 1; distance <= 2; ++distance) {
            const double displaced = pressure + step * distance;
            if (displaced < composition.minimumPressurePascals || displaced > composition.maximumPressurePascals) {
                break;
            }
            auto density = localDensity(composition, state, displaced, melting);
            if (!density) {
                const auto probe = evaluateAtPressureAndEntropy(components, laws, displaced,
                                                                state.specificEntropyJoulesPerKilogramKelvin);
                if (!probe) {
                    if (probe.error().failure == ThermodynamicFailure::unsupportedState) {
                        break;
                    }
                    return std::unexpected(probe.error());
                }
                density = probe->densityKilogramsPerCubicMeter;
            }
            const double squaredSpeed = (displaced - previousPressure) / (*density - previousDensity);
            if (!(squaredSpeed > 0.) || !std::isfinite(squaredSpeed)) {
                return std::unexpected(ThermodynamicError{
                    ThermodynamicFailure::numericalFailure,
                    std::format("Nonpositive or unresolved isentropic stiffness between {} and {} Pa at {} J/(kg K)",
                                previousPressure, displaced, state.specificEntropyJoulesPerKilogramKelvin)});
            }
            maximumSquaredSpeed = std::max(squaredSpeed, maximumSquaredSpeed);
            previousPressure = displaced;
            previousDensity = *density;
        }
    }
    if (!(maximumSquaredSpeed > 0.)) {
        return std::unexpected(ThermodynamicError{
            ThermodynamicFailure::unsupportedState,
            std::format("No supported acoustic interval at {} Pa and {} K", pressure, state.temperatureKelvin)});
    }
    return std::sqrt(maximumSquaredSpeed);
}
} // namespace derivean::simulation::motion
