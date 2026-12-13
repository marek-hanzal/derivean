#include "lava-spreading/fn/LavaVelocity.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::planet {
namespace {

std::optional<double> scaledLavaVelocity(double depthMeters, double distanceMeters, double headMeters,
                                         double gravityMetersPerSecondSquared, double densityKilogramsPerCubicMeter,
                                         double viscosityPascalSeconds, double profileFactor) noexcept {
    if (!(depthMeters >= 0. && std::isfinite(depthMeters) && distanceMeters > 0. && std::isfinite(distanceMeters) &&
          std::isfinite(headMeters) && gravityMetersPerSecondSquared >= 0. &&
          std::isfinite(gravityMetersPerSecondSquared) && densityKilogramsPerCubicMeter > 0. &&
          std::isfinite(densityKilogramsPerCubicMeter) && viscosityPascalSeconds > 0. &&
          std::isfinite(viscosityPascalSeconds))) {
        return std::nullopt;
    }
    if (headMeters <= 0. || depthMeters == 0. || gravityMetersPerSecondSquared == 0.) {
        return 0.;
    }

    // Both B and 2g ΔH can exceed binary64 range even at a finite speed. Extract the
    // powers of two before multiplying and evaluate the denominator in a common speed unit.
    int depthExponent, distanceExponent, headExponent, gravityExponent, densityExponent, viscosityExponent;
    const double depth = std::frexp(depthMeters, &depthExponent);
    const double distance = std::frexp(distanceMeters, &distanceExponent);
    const double head = std::frexp(headMeters, &headExponent);
    const double gravity = std::frexp(gravityMetersPerSecondSquared, &gravityExponent);
    const double density = std::frexp(densityKilogramsPerCubicMeter, &densityExponent);
    const double viscosity = std::frexp(viscosityPascalSeconds, &viscosityExponent);

    const double drag = profileFactor * viscosity * distance / (density * depth * depth);
    const int dragExponent = viscosityExponent + distanceExponent - densityExponent - 2 * depthExponent;
    const double twicePotential = 2. * gravity * head;
    const int potentialExponent = gravityExponent + headExponent;
    const int speedExponent = std::max(dragExponent, potentialExponent / 2);
    const double scaledDrag = std::scalbn(drag, dragExponent - speedExponent);
    const double scaledPotential = std::scalbn(twicePotential, potentialExponent - 2 * speedExponent);

    // Rationalize the positive root to avoid subtracting nearly equal speeds in a thin film.
    const double denominator = scaledDrag + std::sqrt(scaledDrag * scaledDrag + scaledPotential);
    const double speed = std::scalbn(twicePotential / denominator, potentialExponent - speedExponent);
    if (!(speed > 0. && std::isfinite(speed))) {
        return std::nullopt;
    }
    return speed;
}

} // namespace

std::optional<double> lavaVelocityMetersPerSecond(double depthMeters, double distanceMeters, double headMeters,
                                                  double gravityMetersPerSecondSquared,
                                                  double densityKilogramsPerCubicMeter, double viscosityPascalSeconds,
                                                  bool covered) noexcept {
    // Jeffreys flux (Taylor-West et al. 2024, §2.1.1, equation 3). Depth-averaging the velocity
    // profile z(2h-z) gives h²/3 after the factor 1/2. With no slip at both plates the
    // profile becomes z(h-z), giving h²/12. Only a full channel in contact with the roof is covered.
    const double profileFactor = covered ? 12. : 3.;

    // Assume one velocity head lost over the reach: g ΔH = B v + v²/2, B = C μ ℓ / (ρ h²).
    // Multiply the rationalized root by ρ h² above and below to use one division.
    // With six inputs in [2^-96, 2^96], even 2g ΔH (ρ h²)² stays in [2^-767, 2^769].
    const auto direct = [](double value) {
        return value >= 0x1p-96 && value <= 0x1p96;
    };
    if (direct(depthMeters) && direct(distanceMeters) && direct(headMeters) && direct(gravityMetersPerSecondSquared) &&
        direct(densityKilogramsPerCubicMeter) && direct(viscosityPascalSeconds)) [[likely]] {
        const double resistance = profileFactor * viscosityPascalSeconds * distanceMeters;
        const double inertia = densityKilogramsPerCubicMeter * depthMeters * depthMeters;
        const double drive = 2. * gravityMetersPerSecondSquared * headMeters * inertia;
        return drive / (resistance + std::sqrt(resistance * resistance + drive * inertia));
    }

    return scaledLavaVelocity(depthMeters, distanceMeters, headMeters, gravityMetersPerSecondSquared,
                              densityKilogramsPerCubicMeter, viscosityPascalSeconds, profileFactor);
}

} // namespace derivean::simulation::planet
