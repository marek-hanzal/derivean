#include "formation/fn/BuildPreImpactState.hpp"

#include "chemistry/fn/InitialComposition.hpp"
#include "formation/constant/DuniteIsentropes.hpp"
#include "formation/fn/FittedBody.hpp"
#include "formation/fn/PrecursorMantle.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "math/fn/DeterministicHash.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::formation {
namespace {

constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;

std::optional<PrecursorBody> precursor(double fraction, const chemistry::ElementMasses& silicates,
                                       const chemistry::ElementMasses& metals, double entropyDraw) noexcept {
    PrecursorBody body{};
    for (std::size_t index = 0; index < chemistry::elementCount; ++index) {
        body.silicateElements[index] = fraction * silicates[index];
        body.metalElements[index] = fraction * metals[index];
    }
    const double silicateMass = std::accumulate(body.silicateElements.begin(), body.silicateElements.end(), 0.0);
    body.massKilograms = silicateMass + std::accumulate(body.metalElements.begin(), body.metalElements.end(), 0.0);
    body.radiusMeters = fittedRadiusMeters(body.massKilograms);
    // Equation 3 uses uniform-sphere self energies. Keep them separate from mantle internal energy.
    body.selfGravitationalEnergyJoules = bindingEnergyJoules(body.massKilograms, body.radiusMeters);
    body.coreEntropyJoulesPerKilogramKelvin = 1500.0; // Section 2.1, iron core.
    body.mantleEntropyJoulesPerKilogramKelvin =
        entropyDraw < 0.0 ? coldMantleEntropyJoulesPerKilogramKelvin : hotMantleEntropyJoulesPerKilogramKelvin;
    const auto mantle = integratePrecursorMantle(body.massKilograms, silicateMass, body.radiusMeters,
                                                 body.mantleEntropyJoulesPerKilogramKelvin);
    if (!mantle) {
        return {};
    }
    body.mantle = *mantle;
    return body;
}

} // namespace

std::optional<PreImpactState> buildPreImpactState(std::uint64_t seed, double planetMassKilograms,
                                                  std::uint32_t collisionCandidate) noexcept {
    // The scenario holds the combined silicate mass fixed and assigns the rest to metal.
    constexpr double marsMassKilograms = 6.4171e23; // MeltScalingLaw mass unit.
    if (!(planetMassKilograms > magma::bulkSilicateMassKilograms && planetMassKilograms <= 53.0 * marsMassKilograms)) {
        return {};
    }
    // Chemistry, entropy and direction belong to the seed, independently of collision geometry.
    const auto draw = [seed](std::uint64_t index) {
        return math::sampleDeterministicSignedUnit(seed, index);
    };
    const auto silicates =
        chemistry::initialPrimitiveMantle(magma::bulkSilicateMassKilograms, draw(2), draw(3), draw(4));
    const auto metals = chemistry::initialLiquidCore(planetMassKilograms - magma::bulkSilicateMassKilograms);
    // Table 1 and figure S.1. Sample uniformly in mass fraction and in projected annular area.
    // Preserve the original draws 0 through 8. Subsequent pairs start after the normal.
    const std::uint64_t geometry = collisionCandidate == 0 ? 5 : 7 + 2ULL * collisionCandidate;
    const double fraction = std::lerp(0.03, 0.05, 0.5 * (1.0 + draw(geometry)));
    const double sine = std::sqrt(std::lerp(0.25, 0.75, 0.5 * (1.0 + draw(geometry + 1))));
    const auto target = precursor(1.0 - fraction, silicates, metals, draw(0));
    const auto impactor = precursor(fraction, silicates, metals, draw(1));
    if (!target || !impactor) {
        return {};
    }
    const double combinedMass = target->massKilograms + impactor->massKilograms;
    const double separation = target->radiusMeters + impactor->radiusMeters;
    const double reducedMass = target->massKilograms * impactor->massKilograms / combinedMass;
    // Parabolic infall. The kinetic energy at contact is the fall in mutual potential energy.
    const double speed = std::sqrt(2.0 * gravityConstant * combinedMass / separation);
    const double kinetic = 0.5 * reducedMass * speed * speed;
    const double mutual = -gravityConstant * target->massKilograms * impactor->massKilograms / separation;
    const double orbitalEnergy = kinetic + mutual;
    const double mechanical =
        target->selfGravitationalEnergyJoules + impactor->selfGravitationalEnergyJoules + orbitalEnergy;
    const double angularMomentum = reducedMass * separation * speed * sine; // Childs & Steffen (2022), equation 2.
    constexpr double roundoff = 32.0 * std::numeric_limits<double>::epsilon();
    if (!(std::abs(combinedMass - planetMassKilograms) <= roundoff * planetMassKilograms &&
          std::abs(orbitalEnergy) <= roundoff * kinetic && std::isfinite(mechanical) &&
          std::isfinite(angularMomentum))) {
        return {};
    }
    // Uniform solid angle in planet-fixed coordinates. Approximate the axis of
    // peak heating by the contact normal (Nakajima et al., figure 2).
    const double vertical = draw(7);
    const double longitude = std::numbers::pi * draw(8);
    const double horizontal = std::sqrt(1.0 - vertical * vertical);
    const math::Vector3Double normal{horizontal * std::cos(longitude), vertical, horizontal * std::sin(longitude)};
    return PreImpactState{*target, *impactor,       std::asin(sine), speed,  kinetic,
                          mutual,  angularMomentum, mechanical,      normal, collisionCandidate};
}

} // namespace derivean::simulation::formation
