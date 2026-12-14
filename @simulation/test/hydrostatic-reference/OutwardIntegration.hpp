#pragma once
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "hydrostatic-reference/ShootingResult.hpp"
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test::hydrostaticReference {
inline constexpr double massKilograms = 1.e22;
inline constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
inline constexpr double areaFactor = 4 * std::numbers::pi;

inline ShootingState advance(ShootingState state, double distance, ShootingState derivative) {
    return {state.reducedRadiusMeters + distance * derivative.reducedRadiusMeters,
            state.pressurePascals + distance * derivative.pressurePascals,
            state.internalEnergyJoules + distance * derivative.internalEnergyJoules,
            state.gravitationalEnergyJoules + distance * derivative.gravitationalEnergyJoules};
}

// One smooth region. Restart on the other side of a composition jump with unchanged r, p and energies.
inline ShootingState integrate(ShootingState state, double begin, double end, std::size_t steps, const auto& material) {
    const auto derivative = [&](double coordinate, ShootingState sample) -> ShootingState {
        if (coordinate == 0) {
            return {};
        }
        const auto [volumePerKilogram, energyPerKilogram] = material(sample.pressurePascals);
        const double radius = sample.reducedRadiusMeters;
        const double square = radius * radius;
        const double massDerivative = 3 * massKilograms * coordinate * coordinate;
        return {(3 * massKilograms * volumePerKilogram / (areaFactor * square) - radius) / coordinate,
                -3 * gravityConstant * massKilograms * massKilograms * coordinate / (areaFactor * square * square),
                massDerivative * energyPerKilogram,
                -gravityConstant * massKilograms * coordinate * coordinate * massDerivative / radius};
    };
    // Ralston (1962), (4.10)-(4.11). No material sample falls on the vacuum face.
    const double step = (end - begin) / static_cast<double>(steps);
    for (std::size_t index = 0; index < steps; ++index) {
        const double coordinate = begin + static_cast<double>(index) * step;
        const auto first = derivative(coordinate, state);
        const auto second = derivative(coordinate + step / 2, advance(state, step / 2, first));
        const auto third = derivative(coordinate + 3 * step / 4, advance(state, 3 * step / 4, second));
        state = advance(advance(advance(state, 2 * step / 9, first), step / 3, second), 4 * step / 9, third);
    }
    return state;
}

inline ShootingResult shoot(double interiorMassFraction, std::size_t stepsPerRegion, const auto& innerMaterial,
                            const auto& outerMaterial) {
    double centralPressure = 8.e9;
    const double interior = std::cbrt(interiorMassFraction);
    for (unsigned attempt = 0; attempt < 32; ++attempt) {
        const double centralVolume = innerMaterial(centralPressure).first;
        const ShootingState center{std::cbrt(3 * massKilograms * centralVolume / areaFactor), centralPressure};
        const auto boundary = integrate(center, 0, interior, stepsPerRegion, innerMaterial);
        const auto surface = integrate(boundary, interior, 1, stepsPerRegion, outerMaterial);
        if (std::abs(surface.pressurePascals) < 1.e-4) {
            return {centralPressure,
                    1 / centralVolume,
                    interior * boundary.reducedRadiusMeters,
                    boundary.pressurePascals,
                    1 / innerMaterial(boundary.pressurePascals).first,
                    1 / outerMaterial(boundary.pressurePascals).first,
                    surface};
        }
        centralPressure -= surface.pressurePascals;
    }
    throw std::runtime_error(std::format("Reference shooting failed after 32 trials at {} Pa, {} steps per region",
                                         centralPressure, stepsPerRegion));
}
} // namespace derivean::simulation::test::hydrostaticReference
