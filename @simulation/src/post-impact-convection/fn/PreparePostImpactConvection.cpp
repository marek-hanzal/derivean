#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"

#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
#include "post-impact-pressure-phase/fn/ReadPostImpactSilicatePhase.hpp"
#include "thermal-convection/constant/ReferenceSilicateConvection.hpp"
#include "thermal-convection/fn/ComputeConvectiveDiffusivity.hpp"
#include "thermal-convection/fn/SuperadiabaticTemperatureDifference.hpp"
#include "thermal-profile/fn/FindSurfaceConnectedThreshold.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::postImpact {

namespace {

using mixtureRadialCooling::MixtureCoolingShell;
constexpr double mantleDepthMeters = surfaceRadiusMeters - coreRadiusMeters;
constexpr double mantleVolumetricHeatCapacity =
    mantleDensityKilogramsPerCubicMeter * mantleSpecificHeatJoulesPerKilogramKelvin;

} // namespace

void initializeMantleAdiabat(std::span<MixtureCoolingShell> shells) noexcept {
    if (shells.size() < 2) {
        return;
    }
    double outerTemperature = samplePostImpactState(shells.front().midpointDepthMeters)->temperatureKelvin;
    for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
        auto& outer = shells[shellIndex];
        if (outer.inwardBoundaryDepthMeters >= mantleDepthMeters) {
            break;
        }
        const double innerTemperature =
            samplePostImpactState(shells[shellIndex + 1U].midpointDepthMeters)->temperatureKelvin;
        outer.inwardAdiabaticTemperatureRiseRatio = (innerTemperature - outerTemperature) / outerTemperature;
        const double spacing = shells[shellIndex + 1U].midpointDepthMeters - outer.midpointDepthMeters;
        outer.inwardFaceSpacingMeters = spacing;
        // d(log T_ad)/dz = alpha*g/c_p. The reference profile includes local gravity and expansivity.
        outer.inwardThermalExpansionTimesGravity =
            mantleSpecificHeatJoulesPerKilogramKelvin * std::log1p(outer.inwardAdiabaticTemperatureRiseRatio) / spacing;
        const double radiusRatio = 1.0 - outer.inwardBoundaryDepthMeters / surfaceRadiusMeters;
        outer.inwardConvectionFluxPerDiffusivity = mantleVolumetricHeatCapacity * radiusRatio * radiusRatio / spacing;
        outerTemperature = innerTemperature;
    }
}

namespace {

template <typename Shell>
void prepareConvection(std::span<const MixtureCoolingShell> geometry, std::span<Shell> shells,
                       double surfaceTemperatureKelvin) noexcept {
    if (geometry.empty()) {
        return;
    }
    constexpr auto convection = thermalConvection::referenceSilicateConvection;
    constexpr auto phase = phaseChange::dryPeridotitePhaseChange;
    constexpr double rigidBoundaryKelvin =
        std::lerp(phase.liquidusKelvin, phase.solidusKelvin, convection.maximumMobileSolidFraction);
    const bool usesLocalPhase = static_cast<bool>(geometry.front().localEnthalpyTable);
    const auto rigidTemperature = [](const MixtureCoolingShell& shell) {
        const auto& materialPhase = readPostImpactSilicatePhase(shell);
        return std::lerp(materialPhase.liquidusKelvin, materialPhase.solidusKelvin,
                         convection.maximumMobileSolidFraction);
    };
    const auto temperature = [&](const MixtureCoolingShell& shell) {
        return shells[&shell - geometry.data()].equilibrium.temperatureKelvin;
    };
    const auto mantleEnd =
        std::ranges::lower_bound(geometry, mantleDepthMeters, {}, &MixtureCoolingShell::midpointDepthMeters);
    const double lidDepth =
        usesLocalPhase
            ? thermalProfile::findSurfaceConnectedThresholdDepthMeters(
                  std::span(geometry.begin(), mantleEnd), rigidTemperature(geometry.front()) - surfaceTemperatureKelvin,
                  0.0, mantleDepthMeters, &MixtureCoolingShell::midpointDepthMeters,
                  [&](const MixtureCoolingShell& shell) {
                      return rigidTemperature(shell) - temperature(shell);
                  })
            : thermalProfile::findSurfaceConnectedThresholdDepthMeters(
                  geometry, -surfaceTemperatureKelvin, -rigidBoundaryKelvin, mantleDepthMeters,
                  &MixtureCoolingShell::midpointDepthMeters, [&](const MixtureCoolingShell& shell) {
                      return -temperature(shell);
                  });

    for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
        auto& outer = shells[shellIndex];
        const auto& face = geometry[shellIndex];
        const double depth = face.inwardBoundaryDepthMeters;
        if (depth >= mantleDepthMeters) {
            break;
        }
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin = 0.0;
        if (depth <= lidDepth) {
            continue;
        }
        const auto& inner = shells[shellIndex + 1U];
        const double outerTemperature = outer.equilibrium.temperatureKelvin;
        const double innerTemperature = inner.equilibrium.temperatureKelvin;
        const double ratio = face.inwardAdiabaticTemperatureRiseRatio;
        const double excess =
            thermalConvection::positiveSuperadiabaticDifferenceKelvin(outerTemperature, innerTemperature, ratio);
        if (excess == 0.0) {
            continue;
        }
        const double mixingLength = std::min(depth - lidDepth, mantleDepthMeters - depth);
        const double liquidFraction =
            usesLocalPhase
                ? std::min(phaseChange::computeMeltFraction(outerTemperature, readPostImpactSilicatePhase(face)),
                           phaseChange::computeMeltFraction(innerTemperature,
                                                            readPostImpactSilicatePhase(geometry[shellIndex + 1U])))
                : phaseChange::computeMeltFraction(std::min(outerTemperature, innerTemperature), phase);
        const double solidFraction = 1.0 - liquidFraction;
        const double diffusivity = thermalConvection::computeBuoyantDiffusivitySquareMetersPerSecond(
            face.inwardThermalExpansionTimesGravity * (excess / face.inwardFaceSpacingMeters), mixingLength,
            mantleDensityKilogramsPerCubicMeter, solidFraction, convection);
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin =
            diffusivity * face.inwardConvectionFluxPerDiffusivity;
    }
}
} // namespace

void preparePostImpactConvection(std::span<MixtureCoolingShell> shells, double surfaceTemperatureKelvin) noexcept {
    prepareConvection(std::span<const MixtureCoolingShell>{shells}, shells, surfaceTemperatureKelvin);
}

void preparePostImpactConvection(std::span<const MixtureCoolingShell> geometry,
                                 std::span<mixtureRadialCooling::CompactMixtureCoolingShell> shells,
                                 double surfaceTemperatureKelvin) noexcept {
    prepareConvection(geometry, shells, surfaceTemperatureKelvin);
}

double measurePeakMantleConvectivePowerWatts(std::span<const MixtureCoolingShell> shells) noexcept {
    double peakConvectiveFluxPerSurfaceArea = 0.0;
    for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
        const auto& outer = shells[shellIndex];
        if (outer.inwardBoundaryDepthMeters >= mantleDepthMeters) {
            break;
        }
        const auto& inner = shells[shellIndex + 1U];
        const double excess = thermalConvection::positiveSuperadiabaticDifferenceKelvin(
            outer.equilibrium.temperatureKelvin, inner.equilibrium.temperatureKelvin,
            outer.inwardAdiabaticTemperatureRiseRatio);
        peakConvectiveFluxPerSurfaceArea = std::max(
            peakConvectiveFluxPerSurfaceArea, outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin * excess);
    }
    constexpr double area = 4.0 * std::numbers::pi * surfaceRadiusMeters * surfaceRadiusMeters;
    return peakConvectiveFluxPerSurfaceArea * area;
}

} // namespace derivean::simulation::postImpact
