#pragma once

#include <cmath>
#include <optional>

namespace derivean::simulation::planet {

// Bower, Sanan & Wolf (2018), equations 3–8. The caller supplies the mixing
// length at the face and the magnitude of gravity. With zero adiabatic lapse
// rate the driving gradient is the outward temperature drop per metre.
[[nodiscard]] inline std::optional<double> mixingDiffusivitySquareMetersPerSecond(
    double lowerTemperatureKelvin, double upperTemperatureKelvin, double distanceMeters, double mixingLengthMeters,
    double gravityMetersPerSecondSquared, double referenceDensityKilogramsPerCubicMeter, double expansivityPerKelvin,
    double dynamicViscosityPascalSeconds) noexcept {
    const auto nonnegative = [](double value) {
        return value >= 0. && std::isfinite(value);
    };
    const auto positive = [](double value) {
        return value > 0. && std::isfinite(value);
    };
    if (!nonnegative(lowerTemperatureKelvin) || !nonnegative(upperTemperatureKelvin) || !positive(distanceMeters) ||
        !nonnegative(mixingLengthMeters) || !nonnegative(gravityMetersPerSecondSquared) ||
        !positive(referenceDensityKilogramsPerCubicMeter) || !nonnegative(expansivityPerKelvin) ||
        !positive(dynamicViscosityPascalSeconds)) {
        return std::nullopt;
    }
    if (lowerTemperatureKelvin <= upperTemperatureKelvin || mixingLengthMeters == 0. ||
        gravityMetersPerSecondSquared == 0. || expansivityPerKelvin == 0.) {
        return 0.;
    }

    const double dropKelvinPerMeter = (lowerTemperatureKelvin - upperTemperatureKelvin) / distanceMeters;
    const double drivingRateSquared = gravityMetersPerSecondSquared * expansivityPerKelvin * dropKelvinPerMeter;
    const double inertialDiffusivity = 0.25 * mixingLengthMeters * mixingLengthMeters * std::sqrt(drivingRateSquared);
    const double kinematicViscosity = dynamicViscosityPascalSeconds / referenceDensityKilogramsPerCubicMeter;
    if (!positive(inertialDiffusivity) || !positive(kinematicViscosity)) {
        return std::nullopt;
    }

    // The Stokes diffusivity is (16/18) times the inertial diffusivity
    // squared divided by kinematic viscosity. They coincide at Reynolds
    // number 9/8. Take the smaller without squaring either scale.
    const double transitionViscosity = (16. / 18.) * inertialDiffusivity;
    if (kinematicViscosity <= transitionViscosity) {
        return inertialDiffusivity;
    }
    const double viscousDiffusivity = inertialDiffusivity * (transitionViscosity / kinematicViscosity);
    if (viscousDiffusivity == 0.) {
        return std::nullopt;
    }
    return viscousDiffusivity;
}

} // namespace derivean::simulation::planet
