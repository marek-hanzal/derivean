#include "settling-enthalpy/fn/EvaluateSettlingRegion.hpp"

#include "mixture-cooling/fn/ComputeMixtureEnthalpy.hpp"
#include "radial-segregation/fn/BuildInitialComposition.hpp"
#include "radial-segregation/fn/ComputeRadialSettlingFace.hpp"
#include "settling-enthalpy/fn/ComputeSettlingTransfer.hpp"
#include "settling-enthalpy/fn/EquilibrateSettlingShell.hpp"
#include "settling-enthalpy/fn/MeasureSettlingRegion.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>

namespace derivean::simulation::settlingEnthalpy {

namespace {

[[nodiscard]] bool validConfiguration(const CoupledSettlingConfiguration& configuration, double elapsedSeconds) noexcept {
    const auto& sphere = configuration.sphere;
    const auto positiveFinite = [](double value) { return std::isfinite(value) && value > 0.0; };
    const double liquidus = std::max(configuration.dispersedEnthalpy.fusion.liquidusKelvin,
        configuration.carrierEnthalpy.fusion.liquidusKelvin);
    return sphere.shellCount >= 2U && positiveFinite(sphere.radiusMeters) &&
        sphere.dispersedVolumeFraction >= 0.0 && sphere.dispersedVolumeFraction <= 1.0 &&
        positiveFinite(sphere.material.dispersedDensityKilogramsPerCubicMeter) &&
        positiveFinite(sphere.material.carrierDensityKilogramsPerCubicMeter) &&
        positiveFinite(sphere.material.carrierDynamicViscosityPascalSeconds) && positiveFinite(sphere.material.dropletDiameterMeters) &&
        positiveFinite(configuration.initialInnerTemperatureKelvin) && configuration.initialInnerTemperatureKelvin >= liquidus &&
        positiveFinite(configuration.initialOuterTemperatureKelvin) && configuration.initialOuterTemperatureKelvin >= liquidus &&
        std::isfinite(elapsedSeconds) && elapsedSeconds >= 0.0;
}

[[nodiscard]] double prepareSettlingFaces(
    const dropletSettling::LiquidSettlingProperties& material, std::span<const SettlingThermalShell> shells,
    std::span<const double> radii, double volume, std::span<SettlingFaceTransfer> faces
) noexcept {
    double enclosedMass = faces.front().enclosedMassKilograms;
    double previousVolumeRate = 0.0;
    double maximumVolumeRate = 0.0;
    for (std::size_t faceIndex = 1U; faceIndex < shells.size(); ++faceIndex) {
        const double innerFraction = shells[faceIndex - 1U].dispersedVolumeFraction;
        enclosedMass += computeMixtureDensity(material, innerFraction) * volume;
        const auto flow = radialSegregation::computeRadialSettlingFace(material, radii[faceIndex], enclosedMass,
            shells[faceIndex].dispersedVolumeFraction, innerFraction);
        faces[faceIndex].enclosedMassKilograms = enclosedMass;
        faces[faceIndex].inwardRateCubicMetersPerSecond = flow.inwardRateCubicMetersPerSecond;
        maximumVolumeRate = std::max(maximumVolumeRate, flow.maximumRateCubicMetersPerSecond + previousVolumeRate);
        previousVolumeRate = flow.maximumRateCubicMetersPerSecond;
    }
    return maximumVolumeRate;
}

} // namespace

std::optional<SettlingRegion> evaluateSettlingRegion(
    const CoupledSettlingConfiguration& configuration, double elapsedSeconds, std::size_t firstActiveShell,
    std::optional<std::uint64_t> seed
) {
    if (!validConfiguration(configuration, elapsedSeconds) || firstActiveShell > configuration.sphere.shellCount - 2U ||
        (firstActiveShell != 0U && seed)) {
        return std::nullopt;
    }
    const auto& sphere = configuration.sphere;
    const auto& material = sphere.material;
    const auto enthalpyTable = buildSettlingEnthalpyTable(configuration, configuration.referenceTemperatureKelvin);
    if (!enthalpyTable) {
        return std::nullopt;
    }
    const double radius = sphere.radiusMeters;
    const double shellCount = static_cast<double>(sphere.shellCount);
    const double volume = (4.0 * std::numbers::pi / 3.0) * radius * radius * radius / shellCount;
    if (!(volume > 0.0 && std::isfinite(volume))) {
        return std::nullopt;
    }
    const double fixedInteriorMass = static_cast<double>(firstActiveShell) * volume *
        computeMixtureDensity(material, sphere.dispersedVolumeFraction);
    const auto composition = radialSegregation::buildInitialComposition(sphere, seed);
    SettlingRegion result;
    result.initialDispersedVolumeFractions.assign(composition.begin() + firstActiveShell, composition.end());
    const std::size_t activeShellCount = result.initialDispersedVolumeFractions.size();
    std::vector<double> radii(activeShellCount + 1U);
    for (std::size_t faceIndex = 0; faceIndex < radii.size(); ++faceIndex) {
        radii[faceIndex] = radius * std::cbrt(static_cast<double>(firstActiveShell + faceIndex) / shellCount);
    }
    std::vector<SettlingThermalShell> shells;
    shells.reserve(activeShellCount);
    for (std::size_t shellIndex = 0; shellIndex < activeShellCount; ++shellIndex) {
        const double temperature = shellIndex == 0 ? configuration.initialInnerTemperatureKelvin : configuration.initialOuterTemperatureKelvin;
        const double fraction = result.initialDispersedVolumeFractions[shellIndex];
        const auto constituents = shellConstituents(configuration, fraction, volume);
        const double enthalpy = mixtureCooling::computeMixtureEnthalpyJoules(
            constituents, {temperature, 1.0}, configuration.referenceTemperatureKelvin);
        const auto shell = equilibrateSettlingShell(configuration, *enthalpyTable, volume, fraction, enthalpy, 0.0);
        if (!shell) {
            return std::nullopt;
        }
        shells.push_back(*shell);
    }

    result.initial = measureSettlingRegion(configuration, shells, radii, volume, fixedInteriorMass);
    std::vector<SettlingFaceTransfer> faces(radii.size());
    faces.front().enclosedMassKilograms = fixedInteriorMass;
    double currentSeconds = 0.0;
    while (currentSeconds < elapsedSeconds) {
        const double maximumVolumeRate = prepareSettlingFaces(material, shells, radii, volume, faces);
        if (maximumVolumeRate == 0.0) {
            break;
        }
        // Both incident faces share half the monotone Courant limit.
        const double stepSeconds = std::min(elapsedSeconds - currentSeconds, 0.5 * volume / maximumVolumeRate);
        if (!(currentSeconds + stepSeconds > currentSeconds)) {
            return std::nullopt;
        }

        // Every transfer reads the pre-step equilibrium of both donors.
        bool transferred = false;
        for (std::size_t faceIndex = 1U; faceIndex < activeShellCount; ++faceIndex) {
            auto& face = faces[faceIndex];
            face.inwardVolumeCubicMeters = face.inwardRateCubicMetersPerSecond * stepSeconds;
            transferred |= face.inwardVolumeCubicMeters != 0.0;
            face.inwardEnthalpyJoules = computeCounterflowEnthalpyJoules(configuration, face.inwardVolumeCubicMeters,
                shells[faceIndex - 1U].equilibrium, shells[faceIndex].equilibrium);
        }
        if (!transferred) {
            break;
        }
        for (std::size_t shellIndex = 0; shellIndex < activeShellCount; ++shellIndex) {
            const auto next = applyShellTransfers(configuration, *enthalpyTable, shells[shellIndex], radii[shellIndex], radii[shellIndex + 1U],
                volume, faces[shellIndex], faces[shellIndex + 1U]);
            if (!next) {
                return std::nullopt;
            }
            shells[shellIndex] = *next;
        }
        result.lowestInteriorFaceInwardDispersedMassKilograms += faces[1].inwardVolumeCubicMeters *
            material.dispersedDensityKilogramsPerCubicMeter;
        result.lowestInteriorFaceInwardEnthalpyJoules += faces[1].inwardEnthalpyJoules;
        currentSeconds += stepSeconds;
    }
    result.current = measureSettlingRegion(configuration, shells, radii, volume, fixedInteriorMass);
    result.shells.reserve(activeShellCount);
    for (std::size_t shellIndex = 0; shellIndex < activeShellCount; ++shellIndex) {
        result.shells.push_back(readSettlingShell(configuration, shells[shellIndex], volume, radii[shellIndex], radii[shellIndex + 1U]));
    }
    return result;
}

} // namespace derivean::simulation::settlingEnthalpy
