#pragma once

#include "fluid-continuum/constant/FluidContinuumConstants.hpp"
#include "fluid-continuum/schema/FluidMaterialPropertyRow.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::fluidContinuum {

// Uniform Arrhenius temperature-dependent dynamic viscosity [Pa*s] with smooth phase stiffening below liquidus.
// Evaluated identically on CPU reference checks and GPU shaders (zero per-material branches).
[[nodiscard]] inline double evaluateArrheniusDynamicViscosityPascalSeconds(const FluidMaterialPropertyRow& materialRow,
                                                                           double temperatureKelvin) noexcept {
    const double referenceViscosity =
        std::max(static_cast<double>(materialRow.densityViscosityActivationReference.y), 1.0e-6);
    const double activationKelvin =
        std::max(static_cast<double>(materialRow.densityViscosityActivationReference.z), 0.0);
    const double referenceTemperatureKelvin =
        std::max(static_cast<double>(materialRow.densityViscosityActivationReference.w), 50.0);
    const double clampedTemperatureKelvin = std::max(temperatureKelvin, 50.0);

    const double arrheniusExponent = std::clamp(
        activationKelvin * ((1.0 / clampedTemperatureKelvin) - (1.0 / referenceTemperatureKelvin)), -12.0, 14.0);
    double viscosityPascalSeconds = referenceViscosity * std::exp(arrheniusExponent);

    // Continuous crystal-fraction Roscoe/Einstein stiffening across [solidus, liquidus] when liquidus > solidus.
    const double solidusKelvin = static_cast<double>(materialRow.thermalPhaseAndCooling.x);
    const double liquidusKelvin = static_cast<double>(materialRow.thermalPhaseAndCooling.y);
    if (liquidusKelvin > solidusKelvin + 1.0e-3 && clampedTemperatureKelvin < liquidusKelvin) {
        const double solidifiedFraction =
            std::clamp((liquidusKelvin - clampedTemperatureKelvin) / (liquidusKelvin - solidusKelvin), 0.0, 1.0);
        viscosityPascalSeconds *= std::exp(10.0 * solidifiedFraction * solidifiedFraction);
    }
    return std::clamp(viscosityPascalSeconds, 1.0e-6, maximumDynamicViscosityPascalSeconds);
}

// Regularized Bingham-Papanastasiou (1987) effective dynamic viscosity [Pa*s]:
// eta_eff(gamma_dot, T) = eta(T) + (tau_y / gamma_dot) * (1 - exp(-m * gamma_dot)).
// Reference: Papanastasiou, T. C. (1987), Journal of Rheology 31(5), 385-404 (docs/credits.md).
[[nodiscard]] inline double evaluateBinghamPapanastasiouViscosityPascalSeconds(
    const FluidMaterialPropertyRow& materialRow, double temperatureKelvin, double strainRatePerSecond) noexcept {
    const double baseViscosity = evaluateArrheniusDynamicViscosityPascalSeconds(materialRow, temperatureKelvin);
    const double yieldStrengthPascals =
        std::max(static_cast<double>(materialRow.yieldTensionRefractiveDispersion.x), 0.0);
    if (yieldStrengthPascals <= 0.0) {
        return baseViscosity;
    }
    const double safeStrainRate = std::max(std::abs(strainRatePerSecond), minimumRegularizedStrainRatePerSecond);
    const double regularizationFactor = 1.0 - std::exp(-papanastasiouRegularizationExponentSeconds * safeStrainRate);
    const double plasticViscosityContribution = (yieldStrengthPascals / safeStrainRate) * regularizationFactor;
    return std::clamp(baseViscosity + plasticViscosityContribution, 1.0e-6, maximumDynamicViscosityPascalSeconds);
}

// Dimensionless Bingham yield mobilization factor in [0, 1] for shallow-water basal shear stress tau_b = rho*g*h*S.
[[nodiscard]] inline double evaluateBinghamYieldMobilizationFactor(double basalShearStressPascals,
                                                                   double yieldStrengthPascals) noexcept {
    if (yieldStrengthPascals <= 1.0e-6) {
        return 1.0;
    }
    const double excessRatio =
        (basalShearStressPascals - yieldStrengthPascals) / std::max(basalShearStressPascals, 1.0e-6);
    return std::clamp(excessRatio, 0.0, 1.0);
}

// Dimensionless shallow-water Froude number Fr = |u| / sqrt(g * h).
[[nodiscard]] inline double evaluateShallowWaterFroudeNumber(
    double flowSpeedMetersPerSecond, double fluidDepthMeters,
    double gravityMetersPerSecondSquared = standardSurfaceGravityMetersPerSecondSquared) noexcept {
    const double safeDepthMeters = std::max(fluidDepthMeters, 1.0e-3);
    const double waveCelerityMetersPerSecond =
        std::sqrt(std::max(gravityMetersPerSecondSquared, 0.1) * safeDepthMeters);
    return std::max(flowSpeedMetersPerSecond, 0.0) / std::max(waveCelerityMetersPerSecond, 1.0e-5);
}

// Capillary-gravity linear dispersion angular frequency omega(k, h) [rad/s] (Jeschke & Wojtan 2018):
// omega = sqrt((g * k + (sigma / rho) * k^3) * tanh(k * h)).
[[nodiscard]] inline double evaluateCapillaryGravityDispersionAngularFrequencyRadiansPerSecond(
    double wavenumberRadiansPerMeter, double waterDepthMeters,
    double gravityMetersPerSecondSquared = standardSurfaceGravityMetersPerSecondSquared,
    double surfaceTensionNewtonsPerMeter = defaultFluidSurfaceTensionNewtonsPerMeter,
    double densityKilogramsPerCubicMeter = defaultFluidDensityKilogramsPerCubicMeter) noexcept {
    const double safeWavenumber = std::max(wavenumberRadiansPerMeter, 1.0e-5);
    const double safeDepth = std::max(waterDepthMeters, 1.0e-3);
    const double capillaryParameter =
        std::max(surfaceTensionNewtonsPerMeter, 0.0) / std::max(densityKilogramsPerCubicMeter, 1.0);
    const double depthFactor = std::tanh(std::min(safeWavenumber * safeDepth, 20.0));
    const double omegaSquared = (std::max(gravityMetersPerSecondSquared, 0.1) * safeWavenumber +
                                 capillaryParameter * safeWavenumber * safeWavenumber * safeWavenumber) *
                                depthFactor;
    return std::sqrt(std::max(omegaSquared, 0.0));
}

// Phase velocity c_p(k, h) = omega(k, h) / k [m/s].
[[nodiscard]] inline double evaluateCapillaryGravityPhaseVelocityMetersPerSecond(
    double wavenumberRadiansPerMeter, double waterDepthMeters,
    double gravityMetersPerSecondSquared = standardSurfaceGravityMetersPerSecondSquared,
    double surfaceTensionNewtonsPerMeter = defaultFluidSurfaceTensionNewtonsPerMeter,
    double densityKilogramsPerCubicMeter = defaultFluidDensityKilogramsPerCubicMeter) noexcept {
    const double safeWavenumber = std::max(wavenumberRadiansPerMeter, 1.0e-5);
    return evaluateCapillaryGravityDispersionAngularFrequencyRadiansPerSecond(
               safeWavenumber, waterDepthMeters, gravityMetersPerSecondSquared, surfaceTensionNewtonsPerMeter,
               densityKilogramsPerCubicMeter) /
           safeWavenumber;
}

// Analytical group velocity c_g(k, h) = d(omega)/dk [m/s] used by Jeschke & Wojtan (2018) wavelet energy transport.
[[nodiscard]] inline double evaluateCapillaryGravityGroupVelocityMetersPerSecond(
    double wavenumberRadiansPerMeter, double waterDepthMeters,
    double gravityMetersPerSecondSquared = standardSurfaceGravityMetersPerSecondSquared,
    double surfaceTensionNewtonsPerMeter = defaultFluidSurfaceTensionNewtonsPerMeter,
    double densityKilogramsPerCubicMeter = defaultFluidDensityKilogramsPerCubicMeter) noexcept {
    const double safeWavenumber = std::max(wavenumberRadiansPerMeter, 1.0e-5);
    const double safeDepth = std::max(waterDepthMeters, 1.0e-3);
    const double gravity = std::max(gravityMetersPerSecondSquared, 0.1);
    const double capillaryParameter =
        std::max(surfaceTensionNewtonsPerMeter, 0.0) / std::max(densityKilogramsPerCubicMeter, 1.0);
    const double wavenumberDepthProduct = std::min(safeWavenumber * safeDepth, 20.0);
    const double hyperbolicTangentProduct = std::tanh(wavenumberDepthProduct);
    const double hyperbolicSecantProduct = 1.0 / std::cosh(wavenumberDepthProduct);
    const double dispersionTerm =
        gravity * safeWavenumber + capillaryParameter * safeWavenumber * safeWavenumber * safeWavenumber;
    const double dispersionDerivative = gravity + 3.0 * capillaryParameter * safeWavenumber * safeWavenumber;
    const double angularFrequency = std::sqrt(std::max(dispersionTerm * hyperbolicTangentProduct, 1.0e-12));
    const double frequencySquaredDerivative =
        dispersionDerivative * hyperbolicTangentProduct +
        dispersionTerm * safeDepth * hyperbolicSecantProduct * hyperbolicSecantProduct;
    return 0.5 * frequencySquaredDerivative / angularFrequency;
}

// Energy-conserving 2x2 ray-mapping Jacobian refractive caustic multiplier (Shah, Konttinen & Pattanaik 2007).
// Maps flat water (Hessian == 0) to exact 1.0; regularizes focal cusps by solar angular blur so intensity stays finite.
[[nodiscard]] inline double evaluateRefractiveCausticJacobianMultiplier(
    double secondDerivativeEastEast, double secondDerivativeEastSouth, double secondDerivativeSouthSouth,
    double submergedDepthMeters, double refractedLightDownwardCosine, double refractiveIndex,
    double solarAngularDiameterRadians = referenceSolarAngularDiameterRadians) noexcept {
    if (submergedDepthMeters <= 1.0e-5 || refractiveIndex <= 1.0001) {
        return 1.0;
    }
    const double safeDownwardCosine = std::max(refractedLightDownwardCosine, 0.20);
    const double deflectionScale = ((1.0 - (1.0 / refractiveIndex)) / safeDownwardCosine) * submergedDepthMeters;
    const double jacobian00 = 1.0 + deflectionScale * secondDerivativeEastEast;
    const double jacobian01 = deflectionScale * secondDerivativeEastSouth;
    const double jacobian11 = 1.0 + deflectionScale * secondDerivativeSouthSouth;
    const double determinant = jacobian00 * jacobian11 - jacobian01 * jacobian01;
    // Solar-disc angular blur regularization softens caustic cusps physically without blowing up to infinity.
    const double focusFloor = std::clamp(0.18 + 0.45 * solarAngularDiameterRadians * submergedDepthMeters, 0.18, 0.65);
    const double regularizedDeterminant = std::sqrt(determinant * determinant + focusFloor * focusFloor);
    const double normalizedRegularization = std::sqrt(1.0 + focusFloor * focusFloor);
    return std::clamp(normalizedRegularization / std::max(regularizedDeterminant, focusFloor), 0.25, 3.25);
}

// Truong & Yuksel (2018) Narrow-Range Bilateral Depth Filter weight with dynamic [lowerBound, upperBound] range gate.
// Returns weight in [0, 1]; samples strictly outside the narrow depth band contribute 0.0 (preserving sharp edges).
[[nodiscard]] inline double evaluateNarrowRangeBilateralDepthWeight(double centerDepthMeters, double sampleDepthMeters,
                                                                    double narrowRangeThresholdMeters,
                                                                    double spatialSigmaPixels,
                                                                    double pixelOffsetDistance,
                                                                    double& clampedSampleDepthMetersOut) noexcept {
    const double safeThreshold = std::max(narrowRangeThresholdMeters, 1.0e-4);
    const double safeSigma = std::max(spatialSigmaPixels, 0.25);
    const double spatialWeight = std::exp(-0.5 * (pixelOffsetDistance * pixelOffsetDistance) / (safeSigma * safeSigma));
    if (sampleDepthMeters < centerDepthMeters - safeThreshold) {
        clampedSampleDepthMetersOut = centerDepthMeters;
        return 0.0;
    }
    if (sampleDepthMeters > centerDepthMeters + safeThreshold) {
        clampedSampleDepthMetersOut = centerDepthMeters + safeThreshold;
        const double boundaryRange = 1.0;
        return spatialWeight * std::exp(-0.5 * boundaryRange * boundaryRange * 4.0);
    }
    clampedSampleDepthMetersOut = sampleDepthMeters;
    const double normalizedDifference = (sampleDepthMeters - centerDepthMeters) / safeThreshold;
    return spatialWeight * std::exp(-0.5 * normalizedDifference * normalizedDifference);
}

} // namespace derivean::engine::fluidContinuum
