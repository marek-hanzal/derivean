#pragma once
#include "SimulationTestSupport.hpp"
#include "planet-motion/schema/MotionMaterial.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <initializer_list>
#include <limits>

namespace derivean::simulation::test::adiabatic {
inline void checkState(int& failures, const thermodynamics::ThermodynamicState& actual,
                       const thermodynamics::ThermodynamicState& expected) {
    const auto label = std::format("Material at {} Pa, {} K and {} kg/m³", expected.pressurePascals,
                                   expected.temperatureKelvin, expected.densityKilogramsPerCubicMeter);
    requireSimulationNear(failures, label.c_str(), actual.pressurePascals, expected.pressurePascals, .05, "Pa");
    requireSimulationNear(failures, label.c_str(), actual.temperatureKelvin, expected.temperatureKelvin, 1.e-6, "K");
    requireSimulationNear(
        failures, label.c_str(), actual.densityKilogramsPerCubicMeter, expected.densityKilogramsPerCubicMeter,
        32 * std::numeric_limits<double>::epsilon() * expected.densityKilogramsPerCubicMeter, "kg/m³");
    requireSimulationNear(failures, label.c_str(), actual.specificEntropyJoulesPerKilogramKelvin,
                          expected.specificEntropyJoulesPerKilogramKelvin, 1.e-9, "J/(kg K)");
    requireSimulationCondition(failures, actual.components.size() == expected.components.size(), label.c_str());
    for (std::size_t index = 0; index < std::min(actual.components.size(), expected.components.size()); ++index) {
        const auto component = std::format("{} component {}", label, expected.components[index].component);
        requireSimulationCondition(failures, actual.components[index].component == expected.components[index].component,
                                   component.c_str());
        requireSimulationNear(failures, component.c_str(), actual.components[index].liquidMassKilograms,
                              expected.components[index].liquidMassKilograms, 1.e-10, "kg liquid");
    }
}

// Benjelloun (2026), Table 1 and equations 25–27. Perturb V and U at fixed mass
// without asking the production pressure and entropy solver for a displaced state.
inline auto displace(std::span<const world::ComponentMass> components,
                     std::span<const thermodynamics::ComponentLaw> laws,
                     const thermodynamics::ThermodynamicState& state, double strain) {
    const double change = state.volumeCubicMeters * strain;
    return thermodynamics::recoverFromVolumeAndEnergy(components, laws, state.volumeCubicMeters + change,
                                                      state.internalEnergyJoules - state.pressurePascals * change);
}

inline double signal(const thermodynamics::ThermodynamicState& first,
                     const thermodynamics::ThermodynamicState& second) {
    return std::sqrt((second.pressurePascals - first.pressurePascals) /
                     (second.densityKilogramsPerCubicMeter - first.densityKilogramsPerCubicMeter));
}

// Displace V at fixed component mass, using dU = -p dV. The centered pressure
// difference is independent of the production isentropic pressure probes.
inline double compressionSpeed(std::span<const world::ComponentMass> masses,
                               std::span<const thermodynamics::ComponentLaw> laws,
                               const thermodynamics::ThermodynamicState& state, double strain) {
    const auto compressed = displace(masses, laws, state, -strain).value();
    const auto expanded = displace(masses, laws, state, strain).value();
    return signal(compressed, expanded);
}

inline void checkOneSided(int& failures, std::span<const world::ComponentMass> components,
                          std::span<const thermodynamics::ComponentLaw> laws,
                          const thermodynamics::ThermodynamicState& state, const motion::MotionMaterial& result,
                          std::initializer_list<double> directions) {
    if (result.states.empty()) {
        return;
    }
    checkState(failures, result.states.front(), state);
    const auto label =
        std::format("One-sided signal at {} Pa and {} K", state.pressurePascals, state.temperatureKelvin);
    double fastest = 0;
    for (double direction : directions) {
        const auto probe = [&](double strain) {
            const auto other = displace(components, laws, state, strain);
            const auto inputs = std::format("{} with relative volume change {}", label, strain);
            if (!other) {
                requireSimulationCondition(failures, false, (inputs + " " + other.error().reason).c_str());
                return std::numeric_limits<double>::quiet_NaN();
            }
            requireSimulationCondition(
                failures,
                (other->pressurePascals - state.pressurePascals) * strain < 0 &&
                    (other->densityKilogramsPerCubicMeter - state.densityKilogramsPerCubicMeter) * strain < 0,
                inputs.c_str());
            return signal(state, *other);
        };
        const double coarse = probe(direction * 0x1p-20);
        const double fine = probe(direction * 0x1p-21);
        const auto branch = std::format("{} on {}", label, direction < 0 ? "compression" : "expansion");
        requireSimulationNear(failures, branch.c_str(), coarse, fine, .01, "m/s");
        fastest = std::max(fastest, fine);
    }
    requireSimulationNear(failures, label.c_str(), result.soundSpeedMetersPerSecond.front(), fastest, .05, "m/s");
}
} // namespace derivean::simulation::test::adiabatic
