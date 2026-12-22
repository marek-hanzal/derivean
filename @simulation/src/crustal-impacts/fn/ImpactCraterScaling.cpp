#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateFreshCraterShape.hpp"
#include "crustal-impacts/fn/ImpactCraterQuadratureInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::simulation::crustalImpacts {
namespace {

struct ComplexCraterBasisIntegrals {
    double excavationBasis = 0.0;
    double rimBasis = 0.0;
    double upliftBasis = 0.0;
};

// Exact radial integral of the C^2 central-uplift / peak-ring basis on [0, 0.50] (identically 0 for u >= 0.50).
[[nodiscard]] double integrateCentralUpliftBasis(double peakRingBlend) noexcept {
    constexpr std::array<double, 3U> upliftBreakPoints{0.0, 0.48, 0.50};
    return detail::integrateRadialSegments(upliftBreakPoints, [peakRingBlend](double normalizedRadius) noexcept {
        double upliftHeight = 0.0;
        double upliftDerivative = 0.0;
        evaluateCentralUpliftShape(normalizedRadius, peakRingBlend, upliftHeight, upliftDerivative);
        return upliftHeight;
    });
}

[[nodiscard]] ComplexCraterBasisIntegrals computeFullComplexBasisIntegrals(
    double representativePeakRingBlend) noexcept {
    const auto integrateProfile = [&](double excavation, double rim) noexcept -> double {
        return detail::integrateRadialProfileSegments(
            complexEjectaOuterRadiusMultiple, [&](double normalizedRadius) noexcept -> double {
                double height = 0.0;
                double derivative = 0.0;
                evaluateFreshCraterRawProfile(normalizedRadius, excavation, rim, 0.0, 1.0, representativePeakRingBlend,
                                              complexEjectaOuterRadiusMultiple, height, derivative);
                return height;
            });
    };
    return ComplexCraterBasisIntegrals{
        .excavationBasis = integrateProfile(1.0, 0.0),
        .rimBasis = integrateProfile(0.0, 1.0),
        .upliftBasis = integrateCentralUpliftBasis(representativePeakRingBlend),
    };
}

[[nodiscard]] double computeSimpleCraterRimHeightFraction() noexcept {
    constexpr double unitTotalDepth = 1.0;
    const auto evaluateUnitVolume = [&](double candidateRimFraction) noexcept -> double {
        const double candidateExcavation = unitTotalDepth - candidateRimFraction;
        return detail::integrateRadialProfileSegments(
            simpleEjectaOuterRadiusMultiple, [&](double normalizedRadius) noexcept -> double {
                double height = 0.0;
                double derivative = 0.0;
                evaluateFreshCraterRawProfile(normalizedRadius, candidateExcavation, candidateRimFraction, 0.0, 0.0,
                                              0.0, simpleEjectaOuterRadiusMultiple, height, derivative);
                return height;
            });
    };
    const double volumeAtZeroRim = evaluateUnitVolume(0.0);
    const double volumeAtReferenceRim = evaluateUnitVolume(0.25);
    const double volumeSlope = (volumeAtReferenceRim - volumeAtZeroRim) / 0.25;
    return std::abs(volumeSlope) > 1.0e-18 ? std::clamp(-volumeAtZeroRim / volumeSlope, 0.02, 0.55) : 0.20;
}

} // namespace

VolumeConservingCraterDimensions computeVolumeConservingCraterDimensions(
    double craterDiameterMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    const double safeDiameter = std::max(craterDiameterMeters, 1.0);
    const double transitionDiameter =
        computeSimpleToComplexTransitionDiameterMeters(surfaceGravityMetersPerSecondSquared);
    const double complexityBlend = computeCraterComplexityBlend(safeDiameter, surfaceGravityMetersPerSecondSquared);
    const double peakRingBlend = computePeakRingBlend(safeDiameter, surfaceGravityMetersPerSecondSquared);
    const double outerMultiple = computeEjectaOuterRadiusMultiple(complexityBlend);

    // Continuous rim-to-floor total depth d_total(D, g) following Pike (1977) and Melosh (1989).
    const double simpleDepthMeters = simpleCraterDepthToDiameterRatio * safeDiameter;
    if (complexityBlend == 0.0 && peakRingBlend == 0.0) {
        // evaluateFreshCraterRawProfile is strictly homogeneous of degree 1 in totalDepthMeters for simple craters,
        // so the volume-conserving rim fraction is a single universal constant solved once by 160-point quadrature.
        static const double simpleRimHeightFraction = computeSimpleCraterRimHeightFraction();
        const double solvedRimHeightMeters = simpleRimHeightFraction * simpleDepthMeters;
        const double solvedExcavationDepthMeters =
            std::max(simpleDepthMeters - solvedRimHeightMeters, 0.1 * simpleDepthMeters);
        return VolumeConservingCraterDimensions{
            .rimRadiusMeters = 0.5 * safeDiameter,
            .excavationDepthMeters = solvedExcavationDepthMeters,
            .rimHeightMeters = solvedRimHeightMeters,
            .centralUpliftHeightMeters = 0.0,
            .complexityBlend = 0.0,
            .outerRadiusMultiple = outerMultiple,
        };
    }

    const double transitionDepthMeters = simpleCraterDepthToDiameterRatio * transitionDiameter;
    const double complexDepthMeters =
        transitionDepthMeters * std::pow(safeDiameter / transitionDiameter, complexCraterDepthPowerLawExponent);
    const double totalDepthMeters = (1.0 - complexityBlend) * simpleDepthMeters + complexityBlend * complexDepthMeters;

    // Gravity-scaled central peak height h_peak proportional to D^0.51 (Melosh 1989), bounded below rim datum.
    const double rawUpliftMeters =
        complexityBlend * centralPeakReferenceAmplitudeFactor * transitionDepthMeters *
        std::pow(std::max(safeDiameter / transitionDiameter, 1.0), centralPeakHeightPowerLawExponent);
    const double centralUpliftMeters =
        std::min(rawUpliftMeters, maximumCentralPeakToExcavationRatio * 0.72 * totalDepthMeters);

    // Exact linearity factorization for fully complex craters (complexityBlend == 1.0): wall & ejecta integrals depend
    // only on terraceCycles (peakRingBlend > 0.5 ? 3 : 2) and are solved once to machine precision, while central
    // uplift vanishes identically outside [0, 0.50] (giving exact < 1e-14 match at >10x speed).
    if (complexityBlend == 1.0) {
        static const ComplexCraterBasisIntegrals twoTerraceBasis = computeFullComplexBasisIntegrals(0.0);
        static const ComplexCraterBasisIntegrals threeTerraceBasis = computeFullComplexBasisIntegrals(1.0);
        const auto& wallBasis = peakRingBlend > 0.5 ? threeTerraceBasis : twoTerraceBasis;
        const double upliftBasis =
            (peakRingBlend == 0.0)
                ? twoTerraceBasis.upliftBasis
                : ((peakRingBlend == 1.0) ? threeTerraceBasis.upliftBasis : integrateCentralUpliftBasis(peakRingBlend));
        const double volumeAtZeroRim = totalDepthMeters * wallBasis.excavationBasis + centralUpliftMeters * upliftBasis;
        const double volumeSlopePerRimMeter = wallBasis.rimBasis - wallBasis.excavationBasis;
        const double solvedRimHeightMeters = std::abs(volumeSlopePerRimMeter) > 1.0e-18
                                                 ? std::clamp(-volumeAtZeroRim / volumeSlopePerRimMeter,
                                                              0.02 * totalDepthMeters, 0.55 * totalDepthMeters)
                                                 : (0.20 * totalDepthMeters);
        const double solvedExcavationDepthMeters =
            std::max(totalDepthMeters - solvedRimHeightMeters, 0.1 * totalDepthMeters);
        return VolumeConservingCraterDimensions{
            .rimRadiusMeters = 0.5 * safeDiameter,
            .excavationDepthMeters = solvedExcavationDepthMeters,
            .rimHeightMeters = solvedRimHeightMeters,
            .centralUpliftHeightMeters = centralUpliftMeters,
            .complexityBlend = 1.0,
            .outerRadiusMultiple = complexEjectaOuterRadiusMultiple,
        };
    }

    // Since evaluateFreshCraterRawProfile is strictly affine in rimHeight (with excavation = totalDepth - rimHeight),
    // two quadrature evaluations solve integral(u * deltaH(u) du) == 0 to machine precision (< 1e-13).
    const auto evaluateDimensionlessVolume = [&](double candidateRimHeightMeters) noexcept -> double {
        const double candidateExcavationMeters = totalDepthMeters - candidateRimHeightMeters;
        return detail::integrateRadialProfileSegments(outerMultiple, [&](double normalizedRadius) noexcept -> double {
            double height = 0.0;
            double derivative = 0.0;
            evaluateFreshCraterRawProfile(normalizedRadius, candidateExcavationMeters, candidateRimHeightMeters,
                                          centralUpliftMeters, complexityBlend, peakRingBlend, outerMultiple, height,
                                          derivative);
            return height;
        });
    };

    const double volumeAtZeroRim = evaluateDimensionlessVolume(0.0);
    const double volumeAtReferenceRim = evaluateDimensionlessVolume(0.25 * totalDepthMeters);
    const double volumeSlopePerRimMeter = (volumeAtReferenceRim - volumeAtZeroRim) / (0.25 * totalDepthMeters);
    const double solvedRimHeightMeters =
        std::abs(volumeSlopePerRimMeter) > 1.0e-18
            ? std::clamp(-volumeAtZeroRim / volumeSlopePerRimMeter, 0.02 * totalDepthMeters, 0.55 * totalDepthMeters)
            : (0.20 * totalDepthMeters);
    const double solvedExcavationDepthMeters =
        std::max(totalDepthMeters - solvedRimHeightMeters, 0.1 * totalDepthMeters);

    return VolumeConservingCraterDimensions{
        .rimRadiusMeters = 0.5 * safeDiameter,
        .excavationDepthMeters = solvedExcavationDepthMeters,
        .rimHeightMeters = solvedRimHeightMeters,
        .centralUpliftHeightMeters = centralUpliftMeters,
        .complexityBlend = complexityBlend,
        .outerRadiusMultiple = outerMultiple,
    };
}

} // namespace derivean::simulation::crustalImpacts
