#include "post-impact-melt-transfer/fn/SamplePostImpactMeltTransfer.hpp"

#include "damped-oscillator/fn/AdvanceDampedOscillator.hpp"
#include "hydrostatic-head/fn/ComputeHydrostaticHeadPressure.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::postImpact {

std::optional<PostImpactMeltTransfer> samplePostImpactMeltTransfer(
    const PostImpactMeltTransferGeometry& geometry, double initialHeadDifferenceMeters, double elapsedSeconds) noexcept {
    const auto [firstArea, secondArea] = geometry.regionAreasSquareMeters;
    const double depth = geometry.referenceDepthMeters;
    const double density = geometry.densityKilogramsPerCubicMeter;
    const double gravity = geometry.gravityMetersPerSecondSquared;
    const double distance = geometry.centerDistanceMeters;
    const double faceArea = geometry.edgeLengthMeters * depth;
    if (!(firstArea > 0.0 && secondArea > 0.0 && depth > 0.0 && faceArea > 0.0 && density > 0.0 &&
        distance > 0.0 && gravity > 0.0 && geometry.specificEnthalpyJoulesPerKilogram >= 0.0)) return std::nullopt;

    // Ringler et al. (2010), section 3: cell volumes and edge-normal velocity are conjugate via divergence and gradient.
    const double reducedArea = 1.0 / (1.0 / firstArea + 1.0 / secondArea);
    const double initialVolume = reducedArea * initialHeadDifferenceMeters;
    constexpr double maximumRelativeSurfaceOffset = 0.1;
    if (!std::isfinite(initialVolume) ||
        std::abs(initialVolume) > maximumRelativeSurfaceOffset * std::min(firstArea, secondArea) * depth) return std::nullopt;
    const double frequency = std::sqrt(gravity * faceArea / (distance * reducedArea));
    const auto motion = dampedOscillator::advanceDampedOscillator({initialVolume, 0.0}, frequency, 0.0, elapsedSeconds);
    if (!motion) return std::nullopt;

    const auto pressure = hydrostaticHead::computeHydrostaticHeadPressurePascals(density, gravity, motion->displacement / reducedArea);
    const auto initialPressure = hydrostaticHead::computeHydrostaticHeadPressurePascals(density, gravity, initialHeadDifferenceMeters);
    if (!pressure || !initialPressure) return std::nullopt;
    const double velocity = -motion->displacementRatePerSecond / faceArea;
    const double movingMass = density * faceArea * distance;
    const double halfPhase = 0.5 * (frequency * elapsedSeconds);
    const double halfSine = std::sin(halfPhase);
    // The net transfer is proportional to 1 - cos(phase). The half-angle keeps the first small transfers resolvable.
    const double transferredMass = (2.0 * halfSine * halfSine) * (density * initialVolume);
    const std::array masses{density * (firstArea * depth + motion->displacement),
        density * (secondArea * depth - motion->displacement)};
    const double kineticEnergy = 0.5 * movingMass * velocity * velocity;
    const double gravitationalEnergy = 0.5 * *pressure * motion->displacement;
    const double initialGravitationalEnergy = 0.5 * *initialPressure * initialVolume;
    const double force = faceArea * *pressure;
    const double pressureImpulse = (faceArea * *initialPressure / frequency) * std::sin(frequency * elapsedSeconds);
    const std::array enthalpies{masses[0] * geometry.specificEnthalpyJoulesPerKilogram,
        masses[1] * geometry.specificEnthalpyJoulesPerKilogram};
    if (!std::isfinite(kineticEnergy + gravitationalEnergy + initialGravitationalEnergy) || !std::isfinite(force) ||
        !std::isfinite(pressureImpulse) || !std::isfinite(transferredMass) ||
        !std::isfinite(enthalpies[0] + enthalpies[1]) || !std::isfinite(masses[0] + masses[1])) return std::nullopt;
    return PostImpactMeltTransfer{
        elapsedSeconds, 2.0 * std::numbers::pi / frequency,
        {motion->displacement / firstArea, -motion->displacement / secondArea},
        masses, enthalpies, transferredMass, *pressure, force, velocity, movingMass * velocity,
        pressureImpulse, gravitationalEnergy, kineticEnergy, initialGravitationalEnergy,
    };
}

} // namespace derivean::simulation::postImpact
