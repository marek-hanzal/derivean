#include "isentropic/fn/LocalEntropy.hpp"
#include "isentropic/fn/EntropyResolution.hpp"
#include "isentropic/fn/MaterialTrial.hpp"

namespace derivean::simulation::thermodynamics::isentropic {
using namespace mixture;

// Near a regular solution, solve the S04 entropy equation locally at the
// displaced pressure. An unresolved jump or missing branch uses the full solve.
std::optional<PressureTrial> localEntropy(const Composition& composition, double pressure, double entropy,
                                          double temperature, bool onSolidus) {
    const auto resolved = [&](const Balance& balance) {
        const double actual = balance.entropyJoulesPerKelvin / composition.kilograms;
        return std::abs(actual - entropy) <= entropyTolerance(actual, entropy);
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
        trial->balance = *balance;
        return trial;
    }

    double previousTemperature = temperature;
    double previousError = 0.;
    for (unsigned iteration = 0; iteration < 5; ++iteration) {
        auto trial = materialTrial(composition, pressure, temperature);
        if (!trial || std::ranges::any_of(trial->equilibria, [](const auto& equilibrium) {
                return equilibrium.upper.has_value();
            })) {
            return {};
        }
        if (resolved(trial->balance)) {
            return trial;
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
} // namespace derivean::simulation::thermodynamics::isentropic
