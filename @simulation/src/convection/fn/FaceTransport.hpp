#pragma once

#include "convection/fn/MixingLength.hpp"
#include "convection/schema/ExchangeFace.hpp"
#include "interior/schema/MantleShell.hpp"
#include "magma/fn/CompressedSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::simulation::convection {

[[nodiscard]] inline std::optional<ExchangeFace> exchangeFace(const interior::MantleShell& upper,
                                                              const interior::MantleShell& lower,
                                                              double surfaceRadiusMeters,
                                                              double coreRadiusMeters) noexcept {
    const double radius = upper.innerRadiusMeters;
    const double separation = upper.sampleRadiusMeters - lower.sampleRadiusMeters;
    const auto interval = magma::meltingInterval(upper.innerPressurePascals);
    if (!interval || radius != lower.outerRadiusMeters ||
        !(upper.sampleRadiusMeters > radius && radius > lower.sampleRadiusMeters && surfaceRadiusMeters > radius &&
          radius > coreRadiusMeters)) {
        return {};
    }
    const double weight = (upper.sampleRadiusMeters - radius) / separation;
    const auto interpolate = [&](double first, double second) {
        return first + weight * (second - first);
    };
    const double gravity = interpolate(upper.gravityMetersPerSecondSquared, lower.gravityMetersPerSecondSquared);
    const double expansion = interpolate(upper.thermalExpansionPerKelvin, lower.thermalExpansionPerKelvin);
    return ExchangeFace{
        *interval,
        upper.innerPressurePascals,
        interpolate(upper.referenceTemperatureKelvin, lower.referenceTemperatureKelvin),
        interpolate(upper.temperatureResponseToPotentialTemperature, lower.temperatureResponseToPotentialTemperature),
        interpolate(upper.referenceDensityKilogramsPerCubicMeter, lower.referenceDensityKilogramsPerCubicMeter),
        gravity * expansion / separation,
        std::min(surfaceRadiusMeters - radius, radius - coreRadiusMeters),
        separation};
}

// Compare both displaced parcels at the same pressure. Their in-place
// temperatures include adiabatic compression and cannot establish instability.
[[nodiscard]] inline double exchangePerSquareMeterPerSecond(const ExchangeFace& face, double potentialReferenceKelvin,
                                                            double upperEnthalpyPerKilogram,
                                                            double lowerEnthalpyPerKilogram) noexcept {
    if (lowerEnthalpyPerKilogram <= upperEnthalpyPerKilogram) {
        return 0.0;
    }
    const auto upper = magma::evaluateReferenceSilicate(1.0, upperEnthalpyPerKilogram);
    const auto lower = magma::evaluateReferenceSilicate(1.0, lowerEnthalpyPerKilogram);
    if (!upper || !lower) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    const auto sample = [&](const magma::ReferenceSilicatePhase& parcel) {
        return magma::compressedSilicate(parcel, potentialReferenceKelvin, face.temperatureKelvin,
                                         face.temperatureResponse, face.interval);
    };
    const auto rising = sample(*lower);
    const auto sinking = sample(*upper);
    const double contrast = rising.temperatureKelvin - sinking.temperatureKelvin;
    // A few ulps can arise solely from converting joules back to specific
    // enthalpy, phase inversion and displacement. Never advect tracers on
    // the sign of that unresolved difference.
    constexpr double relativeResolution = 8.0 * std::numeric_limits<double>::epsilon();
    if (contrast <= relativeResolution * std::max(rising.temperatureKelvin, sinking.temperatureKelvin)) {
        return 0.0;
    }
    const double liquidTemperature =
        std::max(face.interval.liquidusKelvin, (rising.temperatureKelvin + sinking.temperatureKelvin) * 0.5);
    const double viscosity = dynamicViscosityPascalSeconds((rising.meltFraction + sinking.meltFraction) * 0.5,
                                                           liquidLogViscosity(face.pressurePascals, liquidTemperature));
    const double speed = mixingSpeedMetersPerSecond(face.accelerationPerKelvinPerMeter * contrast, face.lengthMeters,
                                                    viscosity / face.densityKilogramsPerCubicMeter);
    return face.densityKilogramsPerCubicMeter * speed * face.lengthMeters / face.separationMeters;
}

} // namespace derivean::simulation::convection
