#pragma once
#include "isentropic/fn/Isentropic.hpp"
#include "motion-material/AdiabaticChecks.hpp"
#include "motion-material/fn/MaterialEquilibrium.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>

namespace derivean::simulation::test::adiabatic {
inline double branchSignal(int& failures, std::span<const world::ComponentMass> masses,
                           std::span<const thermodynamics::ComponentLaw> laws,
                           const thermodynamics::ThermodynamicState& state) {
    // At least 140 kPa separates the regular centre from the intersection.
    // These work displacements change pressure by less than 90 kPa.
    const double coarse = compressionSpeed(masses, laws, state, 0x1p-23);
    const double fine = compressionSpeed(masses, laws, state, 0x1p-24);
    const auto label = std::format("Work derivative near {} Pa", state.pressurePascals);
    requireSimulationNear(failures, label.c_str(), coarse, fine, .003, "m/s");
    return fine;
}

inline void checkIntersectionProbes(int& failures, std::span<const thermodynamics::ComponentLaw> laws) {
    using namespace thermodynamics;
    constexpr std::array masses{world::ComponentMass{ironComponent, .3}, world::ComponentMass{forsteriteComponent, .7}};
    const auto composition = mixture::bindComposition(masses, laws).value();
    const auto reference =
        evaluateAtPressureAndTemperature(masses, laws, 0., 2400., {}, EvaluationPurpose::condensedReference).value();
    const double entropy = reference.specificEntropyJoulesPerKilogramKelvin;
    const double intersection = laws.back().solidusIntersectionPascals.value();
    for (int distance : {-2, -1, 1, 2}) {
        double pressure = intersection / (1. + distance * 1.e-6);
        const auto probe = [&](double value) {
            return value + distance * (value * 1.e-6);
        };
        if (probe(pressure) != intersection) {
            pressure =
                std::nextafter(pressure, probe(pressure) < intersection ? composition.maximumPressurePascals : 0.);
        }
        const auto label = std::format("Acoustic probe {} from {} Pa to {} Pa", distance, pressure, intersection);
        requireSimulationCondition(failures, probe(pressure) == intersection, label.c_str());
        const auto state = evaluateAtPressureAndEntropy(masses, laws, pressure, entropy).value();
        double expected = branchSignal(failures, masses, laws, state);
        if (std::abs(distance) == 1) {
            const auto across =
                evaluateAtPressureAndEntropy(masses, laws, intersection + distance * (pressure * 1.e-6), entropy)
                    .value();
            expected = std::max(expected, branchSignal(failures, masses, laws, across));
        }
        const auto speed = motion::acousticSpeed(masses, laws, composition, state);
        if (!speed) {
            requireSimulationCondition(failures, false, (label + " " + speed.error().reason).c_str());
            continue;
        }
        requireSimulationNear(failures, label.c_str(), *speed, expected, .05, "m/s");
    }
}
} // namespace derivean::simulation::test::adiabatic
