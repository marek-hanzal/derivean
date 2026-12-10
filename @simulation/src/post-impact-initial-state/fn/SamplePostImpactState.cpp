#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"

#include "gravity/fn/ComputeHomogeneousSphereGravity.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-initial-state/fn/IntegratePostImpactMantleGravity.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

namespace {

[[nodiscard]] constexpr double mantlePressurePascals(double radiusMeters) noexcept {
    return mantleDensityKilogramsPerCubicMeter *
           integratePostImpactMantleGravity(0.0, surfaceRadiusMeters - radiusMeters);
}

[[nodiscard]] double mantleTemperatureKelvin(double pressurePascals) noexcept {
    // Integrate d(log T)/dP = alpha(P)/(density * specific heat) with the fully liquid adiabat.
    constexpr double pressureScalePascals = mantleReferenceBulkModulusPascals / mantleBulkModulusPressureDerivative;
    const double integratedExpansion =
        (mantleSurfaceExpansionPerKelvin * mantleReferenceBulkModulusPascals) *
        std::expm1(std::log1p(pressurePascals / pressureScalePascals) / mantleBulkModulusPressureDerivative);
    return mantlePotentialTemperatureKelvin *
           std::exp(integratedExpansion /
                    (mantleDensityKilogramsPerCubicMeter * mantleSpecificHeatJoulesPerKilogramKelvin));
}

} // namespace

std::optional<PostImpactShellState> samplePostImpactState(double depthBelowMantleSurfaceMeters) noexcept {
    if (!(depthBelowMantleSurfaceMeters >= 0.0 && depthBelowMantleSurfaceMeters <= surfaceRadiusMeters)) {
        return std::nullopt;
    }
    const double radius = surfaceRadiusMeters - depthBelowMantleSurfaceMeters;
    if (radius >= coreRadiusMeters) {
        const double pressure = mantlePressurePascals(radius);
        return PostImpactShellState{mantleTemperatureKelvin(pressure), pressure, mantleDensityKilogramsPerCubicMeter,
                                    0.0, 1.0};
    }

    constexpr double boundaryPressurePascals = mantlePressurePascals(coreRadiusMeters);
    constexpr double boundaryGravity = gravity::computeHomogeneousSphereGravityMetersPerSecondSquared(
        coreRadiusMeters, coreDensityKilogramsPerCubicMeter);
    const double potentialDrop =
        0.5 * boundaryGravity * (coreRadiusMeters - radius) * (1.0 + radius / coreRadiusMeters);
    const double pressure = boundaryPressurePascals + coreDensityKilogramsPerCubicMeter * potentialDrop;
    const double temperature =
        mantleTemperatureKelvin(boundaryPressurePascals) *
        std::exp(coreThermalExpansionPerKelvin * potentialDrop / coreSpecificHeatJoulesPerKilogramKelvin);
    return PostImpactShellState{temperature, pressure, coreDensityKilogramsPerCubicMeter, 1.0, 1.0};
}

} // namespace derivean::simulation::postImpact
