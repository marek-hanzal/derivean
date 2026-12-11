#pragma once

#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::secularThermal {

// Gravity-scaled mantle adiabatic base temperature ratio T_base / T_pot = exp(alpha * g * D / c_p):
// exact 1.62 at Earth gravity g_n, smoothly reducing to isothermal 1.0 as g -> 0+.
[[nodiscard]] inline double computeMantleAdiabaticBaseTemperatureRatio(
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared <= 0.0) {
        return 1.0;
    }
    const double gravityRatio = surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared;
    if (gravityRatio == 1.0) {
        return mantleAdiabaticBaseTemperatureRatio;
    }
    return std::exp(std::log(mantleAdiabaticBaseTemperatureRatio) * gravityRatio);
}

// Labrosse (2015) parabolic solid inner-core radius R_ic(T_CMB) [m].
[[nodiscard]] double computeInnerCoreRadiusMeters(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Solid inner-core mass M_ic(T_CMB) = (4/3) * pi * rho_ic * R_ic^3 [kg].
[[nodiscard]] double computeInnerCoreMassKilograms(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Total iron-core enthalpy E_c(T_CMB) = C_c * T_CMB - L_eff * M_ic(T_CMB) [J].
[[nodiscard]] double computeCoreEnthalpyJoules(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Exact derivative dE_c / dT_CMB >= C_c > 0 [J/K].
[[nodiscard]] double computeCoreEnthalpyDerivativeJoulesPerKelvin(double coreMantleBoundaryTemperatureKelvin) noexcept;

// Exact inversion of computeCoreEnthalpyJoules via safeguarded Newton-bisection.
[[nodiscard]] double invertCoreTemperatureFromEnthalpyKelvin(double coreEnthalpyJoules) noexcept;

// Ratio of core-mantle boundary area (4*pi*R_CMB^2) to actual planetary mesh surface area.
[[nodiscard]] double computeCoreToSurfaceAreaRatio(double planetSurfaceAreaSquareMeters) noexcept;

// Magma-ocean convective boundary-layer transfer enhancement factor (1 in solid mantle, up to boost in full melt).
[[nodiscard]] inline double computeCoreMantleBoundaryMagmaBoost(double mantleMeltFraction) noexcept {
    return 1.0 + (coreMantleBoundaryMagmaOceanTransferBoostFactor - 1.0) * std::clamp(mantleMeltFraction, 0.0, 1.0);
}

// Halley-refined cube root using a positive warm-start seed within [0.5, 2] of value, falling back to std::cbrt.
[[nodiscard]] inline double refineCubeRootEstimate(double value, double seed) noexcept {
    if (seed > 0.0) {
        const double seedCubed = seed * seed * seed;
        if (value > 0.5 * seedCubed && value < 2.0 * seedCubed) {
            double root = seed;
            for (int pass = 0; pass < 3; ++pass) {
                const double cubed = root * root * root;
                if (std::abs(cubed - value) <= 1.0e-15 * value) {
                    return root;
                }
                root *= (cubed + 2.0 * value) / (2.0 * cubed + value);
            }
            return root;
        }
    }
    return std::cbrt(value);
}

// Single-owner bidirectional CMB flux law projected to unit planetary surface area:
// Fourier conduction for both signs of dT plus supercritical dT^(4/3) convection strictly for unstable dT > 0.
[[nodiscard]] inline double evaluateCoreMantleBoundarySurfaceFluxAndDerivative(double temperatureJumpKelvin,
                                                                               double conductiveSurfaceConductance,
                                                                               double convectiveSurfacePrefactor,
                                                                               double& cubeRootSeedInOut,
                                                                               double& jumpDerivativeOut) noexcept {
    double flux = conductiveSurfaceConductance * temperatureJumpKelvin;
    double derivative = conductiveSurfaceConductance;
    if (temperatureJumpKelvin > 0.0 && convectiveSurfacePrefactor > 0.0) {
        cubeRootSeedInOut = refineCubeRootEstimate(temperatureJumpKelvin, cubeRootSeedInOut);
        const double convectivePart = convectiveSurfacePrefactor * temperatureJumpKelvin * cubeRootSeedInOut;
        flux += convectivePart;
        // q_conv proportional to dT^(4/3), so dq_conv / d(dT) = (4/3) * q_conv / dT (vanishes continuously at dT = 0+).
        derivative += (4.0 / 3.0) * convectivePart / temperatureJumpKelvin;
    }
    jumpDerivativeOut = derivative;
    return flux;
}

// Core-mantle boundary heat flux projected to unit planetary surface area [W/m^2]
// so integrating over actual mesh surface area equals 4*pi*R_CMB^2 * q_CMB identically.
[[nodiscard]] double computeCoreMantleBoundaryHeatFluxAtSurfaceWattsPerSquareMeter(
    double coreMantleBoundaryTemperatureKelvin, double mantlePotentialTemperatureKelvin, double mantleMeltFraction,
    double coreToSurfaceAreaRatio = coreMantleBoundarySurfaceAreaSquareMeters /
                                    (4.0 * std::numbers::pi * planetReferenceRadiusMeters *
                                     planetReferenceRadiusMeters),
    double* temperatureJumpDerivativeOut = nullptr,
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared) noexcept;

} // namespace derivean::simulation::secularThermal
