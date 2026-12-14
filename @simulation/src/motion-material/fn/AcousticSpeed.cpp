#include "isentropic/fn/Isentropic.hpp"
#include "isentropic/fn/LocalEntropy.hpp"
#include "motion-material/fn/MaterialEquilibrium.hpp"
#include <format>

namespace derivean::simulation::motion {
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
    const auto sample = [&](double pressurePascals) {
        return evaluateAtPressureAndEntropy(components, laws, pressurePascals,
                                            state.specificEntropyJoulesPerKilogramKelvin);
    };
    // Benjelloun (2026), equations 49 and 56–60. Probe both directions at
    // fixed mixture entropy. Compare adjacent intervals separately, including
    // the outgoing slopes on either side of an invariant three-phase point.
    const double increment = std::max(10000., pressure * 1.e-6);
    double maximumSquaredSpeed = 0.;
    for (double step : {-increment, increment}) {
        double previousPressure = pressure;
        double previousDensity = state.densityKilogramsPerCubicMeter;
        for (int distance = 1; distance <= 2; ++distance) {
            const double requested = pressure + step * distance;
            double displaced = requested;
            if (displaced < composition.minimumPressurePascals || displaced > composition.maximumPressurePascals) {
                break;
            }
            const auto local =
                displaced == lastLaw.solidusIntersectionPascals
                    ? std::nullopt
                    : isentropic::localEntropy(composition, displaced, state.specificEntropyJoulesPerKilogramKelvin,
                                               state.temperatureKelvin, melting);
            double density;
            if (local) {
                density = composition.kilograms / local->balance.volumeCubicMeters;
            } else {
                auto probe = sample(displaced);
                // Pressure and entropy cannot fix the density inside a three-phase
                // section. End the incoming interval on its own regular branch.
                if (!probe && probe.error().failure == ThermodynamicFailure::ambiguousState &&
                    displaced == lastLaw.solidusIntersectionPascals) {
                    displaced = std::nextafter(requested, previousPressure);
                    probe = sample(displaced);
                }
                if (!probe) {
                    if (probe.error().failure == ThermodynamicFailure::unsupportedState) {
                        break;
                    }
                    return std::unexpected(probe.error());
                }
                density = probe->densityKilogramsPerCubicMeter;
            }
            const double squaredSpeed = (displaced - previousPressure) / (density - previousDensity);
            if (!(squaredSpeed > 0.) || !std::isfinite(squaredSpeed)) {
                return std::unexpected(ThermodynamicError{
                    ThermodynamicFailure::numericalFailure,
                    std::format("Nonpositive or unresolved isentropic stiffness between {} and {} Pa at {} J/(kg K)",
                                previousPressure, displaced, state.specificEntropyJoulesPerKilogramKelvin)});
            }
            maximumSquaredSpeed = std::max(squaredSpeed, maximumSquaredSpeed);
            previousPressure = displaced;
            previousDensity = density;
            if (displaced != requested && distance == 1) {
                // Restart the second interval on the outgoing branch. The density
                // jump at fixed pressure contributes no positive stiffness.
                previousPressure = std::nextafter(requested, requested + step);
                const auto outgoing = sample(previousPressure);
                if (!outgoing) {
                    if (outgoing.error().failure == ThermodynamicFailure::unsupportedState) {
                        break;
                    }
                    return std::unexpected(outgoing.error());
                }
                previousDensity = outgoing->densityKilogramsPerCubicMeter;
            }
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
