#pragma once
#include "hydrostatic-reference/OutwardIntegration.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include <utility>

namespace derivean::simulation::test::hydrostaticReference {
enum class Profile { solidIron, liquidIron, layered };

inline constexpr double temperatureKelvin(Profile profile) {
    return profile == Profile::solidIron ? 1500 : 2400;
}

inline constexpr double interiorMassFraction(Profile profile) {
    return profile == Profile::layered ? 0.5 : 0.125;
}

// Independent additive rule on one kilogram. The two S04 component laws are shared with production.
inline std::pair<double, double> specificProperties(const thermodynamics::ComponentLaw& law, double pressurePascals,
                                                    double temperature) {
    const auto result = law.evaluate(pressurePascals, temperature, thermodynamics::EvaluationPurpose::occupiedVolume);
    if (!result) {
        throw std::runtime_error("Reference material failure: " + result.error().reason);
    }
    if (result->upper) {
        throw std::runtime_error(std::format("Unresolved reference phase of {} at {} Pa, {} K", law.component,
                                             pressurePascals, temperature));
    }
    const auto& phase = result->lower;
    return {phase.solidVolumeCubicMetersPerKilogram + phase.liquidVolumeCubicMetersPerKilogram,
            phase.specificInternalEnergyJoulesPerKilogram};
}

inline ShootingResult integrateProfile(Profile profile, std::size_t stepsPerRegion) {
    const auto iron = thermodynamics::ironLaw();
    const auto silicate = thermodynamics::forsteriteLaw();
    const auto metal = [&](double pressure) {
        return specificProperties(iron, pressure, temperatureKelvin(profile));
    };
    const auto outer = [&](double pressure) {
        const auto pure = metal(pressure);
        if (profile != Profile::layered) {
            return pure;
        }
        const auto mineral = specificProperties(silicate, pressure, temperatureKelvin(profile));
        return std::pair{0.3 * pure.first + 0.7 * mineral.first, 0.3 * pure.second + 0.7 * mineral.second};
    };
    return shoot(interiorMassFraction(profile), stepsPerRegion, metal, outer);
}
} // namespace derivean::simulation::test::hydrostaticReference
