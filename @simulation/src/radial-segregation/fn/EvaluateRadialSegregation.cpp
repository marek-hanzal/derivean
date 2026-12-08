#include "radial-segregation/fn/EvaluateRadialSegregation.hpp"

#include "droplet-settling/fn/ComputeSettlingFlux.hpp"
#include "droplet-settling/fn/ComputeSettlingLaw.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/ComputeShellGravitationalEnergy.hpp"
#include "radial-segregation/fn/BuildInitialComposition.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::radialSegregation {

namespace {

struct Inventory {
    double dispersedMassKilograms = 0.0;
    double carrierMassKilograms = 0.0;
    double radiusMomentKilogramMeters = 0.0;
    double gravityJoules = 0.0;
};

constexpr double sphereSolidAngle = 4.0 * std::numbers::pi;

[[nodiscard]] Inventory measureInventory(
    const dropletSettling::LiquidSettlingProperties& material,
    std::span<const double> radiiMeters,
    std::span<const double> fractions,
    double shellVolumeCubicMeters
) noexcept {
    Inventory inventory;
    double enclosedMassKilograms = 0.0;
    const double radiusMomentWeight = std::numbers::pi / shellVolumeCubicMeters;
    for (std::size_t shellIndex = 0; shellIndex < fractions.size(); ++shellIndex) {
        const double innerRadius = radiiMeters[shellIndex];
        const double outerRadius = radiiMeters[shellIndex + 1U];
        const double dispersedDensity = fractions[shellIndex] * material.dispersedDensityKilogramsPerCubicMeter;
        const double carrierDensity = (1.0 - fractions[shellIndex]) * material.carrierDensityKilogramsPerCubicMeter;
        const double density = dispersedDensity + carrierDensity;
        const double dispersedMass = dispersedDensity * shellVolumeCubicMeters;
        const double meanShellRadius = radiusMomentWeight * (outerRadius - innerRadius) * (outerRadius + innerRadius) *
            (outerRadius * outerRadius + innerRadius * innerRadius);
        inventory.dispersedMassKilograms += dispersedMass;
        inventory.carrierMassKilograms += carrierDensity * shellVolumeCubicMeters;
        inventory.radiusMomentKilogramMeters += dispersedMass * meanShellRadius;
        inventory.gravityJoules += gravity::computeShellGravitationalEnergyJoules(
            innerRadius, outerRadius, density, enclosedMassKilograms
        );
        enclosedMassKilograms += density * shellVolumeCubicMeters;
    }
    return inventory;
}

[[nodiscard]] double prepareFluxes(
    const dropletSettling::LiquidSettlingProperties& material,
    std::span<const double> radiiMeters,
    std::span<const double> fractions,
    double shellVolumeCubicMeters,
    std::span<double> inwardRatesCubicMetersPerSecond
) noexcept {
    double enclosedMassKilograms = 0.0;
    double maximumVolumeRate = 0.0;
    double previousVolumeRate = 0.0;
    for (std::size_t interfaceIndex = 1U; interfaceIndex < fractions.size(); ++interfaceIndex) {
        const double innerFraction = fractions[interfaceIndex - 1U];
        const double density = std::lerp(material.carrierDensityKilogramsPerCubicMeter,
            material.dispersedDensityKilogramsPerCubicMeter, innerFraction);
        enclosedMassKilograms += density * shellVolumeCubicMeters;
        const double radius = radiiMeters[interfaceIndex];
        const double gravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
            enclosedMassKilograms / (radius * radius);
        const auto settling = dropletSettling::computeSettlingLaw(material, gravity);
        const double area = sphereSolidAngle * radius * radius;
        inwardRatesCubicMetersPerSecond[interfaceIndex] = area * dropletSettling::computeInwardSettlingFluxMetersPerSecond(
            fractions[interfaceIndex], innerFraction, settling
        );
        const double volumeRate = area * std::abs(settling.inwardTerminalSpeedMetersPerSecond);
        maximumVolumeRate = std::max(maximumVolumeRate, volumeRate + previousVolumeRate);
        previousVolumeRate = volumeRate;
    }
    return maximumVolumeRate;
}

[[nodiscard]] bool validConfiguration(const RadialSegregationConfiguration& configuration, double elapsedSeconds) noexcept {
    const auto& material = configuration.material;
    const auto positiveFinite = [](double value) { return std::isfinite(value) && value > 0.0; };
    return configuration.shellCount >= 2U && positiveFinite(configuration.radiusMeters) &&
        configuration.dispersedVolumeFraction >= 0.0 && configuration.dispersedVolumeFraction <= 1.0 &&
        positiveFinite(material.dispersedDensityKilogramsPerCubicMeter) &&
        positiveFinite(material.carrierDensityKilogramsPerCubicMeter) &&
        positiveFinite(material.carrierDynamicViscosityPascalSeconds) && positiveFinite(material.dropletDiameterMeters) &&
        std::isfinite(elapsedSeconds) && elapsedSeconds >= 0.0;
}

[[nodiscard]] double meanDispersedRadius(const Inventory& inventory) noexcept {
    return inventory.dispersedMassKilograms > 0.0 ? inventory.radiusMomentKilogramMeters / inventory.dispersedMassKilograms : 0.0;
}

} // namespace

std::optional<RadialSegregationState> evaluateRadialSegregation(
    const RadialSegregationConfiguration& configuration,
    double elapsedSeconds,
    std::optional<std::uint64_t> seed
) {
    if (!validConfiguration(configuration, elapsedSeconds)) {
        return std::nullopt;
    }
    const double shellCount = static_cast<double>(configuration.shellCount);
    const double radius = configuration.radiusMeters;
    const double shellVolume = sphereSolidAngle / 3.0 * radius * radius * radius / shellCount;
    const auto& material = configuration.material;
    std::vector<double> radii(configuration.shellCount + 1U);
    for (std::size_t interfaceIndex = 0; interfaceIndex < radii.size(); ++interfaceIndex) {
        radii[interfaceIndex] = radius * std::cbrt(static_cast<double>(interfaceIndex) / shellCount);
    }
    auto initialFractions = buildInitialComposition(configuration, seed);
    auto fractions = initialFractions;
    const auto initialInventory = measureInventory(material, radii, fractions, shellVolume);
    auto inventory = initialInventory;
    double heatJoules = 0.0;
    double currentSeconds = 0.0;
    // The closed boundaries keep the first and last rates at zero for every update.
    std::vector<double> inwardRates(radii.size(), 0.0);
    while (currentSeconds < elapsedSeconds) {
        const double maximumVolumeRate = prepareFluxes(material, radii, fractions, shellVolume, inwardRates);
        if (maximumVolumeRate == 0.0) {
            break;
        }
        // |d(C (1-C)^n)/dC| <= 1 for the n >= 1 in the settling law. Use half the
        // monotonic Courant limit, based on the sum of the incident face rates.
        const double stepSeconds = std::min(elapsedSeconds - currentSeconds, 0.5 * shellVolume / maximumVolumeRate);
        if (!(currentSeconds + stepSeconds > currentSeconds) || !std::isfinite(shellVolume)) {
            return std::nullopt;
        }
        bool moved = false;
        for (std::size_t shellIndex = 0; shellIndex < fractions.size(); ++shellIndex) {
            const double movedFraction = (inwardRates[shellIndex + 1U] - inwardRates[shellIndex]) * (stepSeconds / shellVolume);
            const double updatedFraction = fractions[shellIndex] + movedFraction;
            if (!(updatedFraction >= 0.0 && updatedFraction <= 1.0)) {
                return std::nullopt;
            }
            moved |= updatedFraction != fractions[shellIndex];
            fractions[shellIndex] = updatedFraction;
        }
        if (!moved) {
            break;
        }
        const auto nextInventory = measureInventory(material, radii, fractions, shellVolume);
        heatJoules += inventory.gravityJoules - nextInventory.gravityJoules;
        inventory = nextInventory;
        currentSeconds += stepSeconds;
    }
    return RadialSegregationState{
        std::move(initialFractions), std::move(fractions),
        initialInventory.dispersedMassKilograms, inventory.dispersedMassKilograms,
        initialInventory.carrierMassKilograms, inventory.carrierMassKilograms,
        meanDispersedRadius(initialInventory), meanDispersedRadius(inventory),
        initialInventory.gravityJoules, inventory.gravityJoules, heatJoules,
    };
}

} // namespace derivean::simulation::radialSegregation
