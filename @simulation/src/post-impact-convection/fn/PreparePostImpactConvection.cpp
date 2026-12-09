#include "post-impact-convection/fn/PreparePostImpactConvection.hpp"

#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "phase-change/fn/PhaseThermodynamics.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "post-impact-initial-state/fn/SamplePostImpactState.hpp"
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
        const double innerTemperature = samplePostImpactState(shells[shellIndex + 1U].midpointDepthMeters)->temperatureKelvin;
        outer.inwardAdiabaticTemperatureRiseRatio = (innerTemperature - outerTemperature) / outerTemperature;
        outerTemperature = innerTemperature;
    }
}

void preparePostImpactConvection(std::span<MixtureCoolingShell> shells, double surfaceTemperatureKelvin) noexcept {
    constexpr auto convection = thermalConvection::referenceSilicateConvection;
    constexpr auto phase = phaseChange::dryPeridotitePhaseChange;
    constexpr double rigidBoundaryKelvin = std::lerp(phase.liquidusKelvin, phase.solidusKelvin,
        convection.maximumMobileSolidFraction);
    const double lidDepth = thermalProfile::findSurfaceConnectedThresholdDepthMeters(
        std::span<const MixtureCoolingShell>{shells}, -surfaceTemperatureKelvin, -rigidBoundaryKelvin, mantleDepthMeters,
        &MixtureCoolingShell::midpointDepthMeters,
        [](const MixtureCoolingShell& shell) { return -shell.equilibrium.temperatureKelvin; });
    constexpr double heatCapacity = mantleDensityKilogramsPerCubicMeter * mantleSpecificHeatJoulesPerKilogramKelvin;

    for (std::size_t shellIndex = 0; shellIndex + 1U < shells.size(); ++shellIndex) {
        auto& outer = shells[shellIndex];
        const double depth = outer.inwardBoundaryDepthMeters;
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
        const double ratio = outer.inwardAdiabaticTemperatureRiseRatio;
        const double excess = thermalConvection::positiveSuperadiabaticDifferenceKelvin(outerTemperature, innerTemperature, ratio);
        if (excess == 0.0) {
            continue;
        }
        const double spacing = inner.midpointDepthMeters - outer.midpointDepthMeters;
        const double mixingLength = std::min(depth - lidDepth, mantleDepthMeters - depth);
        const double solidFraction = 1.0 - phaseChange::computeMeltFraction(std::min(outerTemperature, innerTemperature), phase);
        // d(log T_ad)/dz = alpha*g/c_p. The reference profile already includes the local gravity and expansivity.
        const double expansionTimesGravity = mantleSpecificHeatJoulesPerKilogramKelvin * std::log1p(ratio) / spacing;
        const double diffusivity = thermalConvection::computeBuoyantDiffusivitySquareMetersPerSecond(
            expansionTimesGravity * (excess / spacing), mixingLength, mantleDensityKilogramsPerCubicMeter, solidFraction, convection);
        const double radiusRatio = 1.0 - depth / surfaceRadiusMeters;
        outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin = diffusivity * heatCapacity * radiusRatio * radiusRatio / spacing;
    }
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
            outer.equilibrium.temperatureKelvin, inner.equilibrium.temperatureKelvin, outer.inwardAdiabaticTemperatureRiseRatio);
        peakConvectiveFluxPerSurfaceArea = std::max(peakConvectiveFluxPerSurfaceArea,
            outer.inwardConvectiveConductanceWattsPerSquareMeterKelvin * excess);
    }
    constexpr double area = 4.0 * std::numbers::pi * surfaceRadiusMeters * surfaceRadiusMeters;
    return peakConvectiveFluxPerSurfaceArea * area;
}

} // namespace derivean::simulation::postImpact
