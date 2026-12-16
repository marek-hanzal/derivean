#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/EvaluateImpactCraterProfile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

namespace derivean::simulation::crustalImpacts {
namespace {

// 16-point Gauss-Legendre quadrature nodes and weights on [-1, 1] (Abramowitz & Stegun Table 25.4).
constexpr std::array<double, 16U> gaussLegendreNodes{
    -0.98940093499164993260, -0.94457502307323257608, -0.86563120238783174388, -0.75540440835500303390,
    -0.61787624440264374845, -0.45801677765722738634, -0.28160355077925891323, -0.09501250983763744019,
    0.09501250983763744019,  0.28160355077925891323,  0.45801677765722738634,  0.61787624440264374845,
    0.75540440835500303390,  0.86563120238783174388,  0.94457502307323257608,  0.98940093499164993260,
};
constexpr std::array<double, 16U> gaussLegendreWeights{
    0.02715245941175409485, 0.06225352393864789286, 0.09515851168249278481, 0.12462897125553387205,
    0.14959598881657673208, 0.16915651939500253819, 0.18260341504492358887, 0.18945061045506849629,
    0.18945061045506849629, 0.18260341504492358887, 0.16915651939500253819, 0.14959598881657673208,
    0.12462897125553387205, 0.09515851168249278481, 0.06225352393864789286, 0.02715245941175409485,
};

// Piecewise-smooth Gauss-Legendre integration across each C^infinity subinterval of the crater profile:
// [0, 0.48], [0.48, 0.50], [0.50, 0.96], [0.96, 1.00], [1.00, 1.04], [1.04, 1.15], [1.15, outerRadiusMultiple].
template <typename Integrand>
[[nodiscard]] double integrateRadialProfileSegments(double outerRadiusMultiple, Integrand&& integrand) noexcept {
    const std::array<double, 8U> breakPoints{0.0, 0.48, 0.50, 0.96, 1.00, 1.04, 1.15, outerRadiusMultiple};
    double integralSum = 0.0;
    for (std::size_t segment = 0U; segment + 1U < breakPoints.size(); ++segment) {
        const double lower = breakPoints[segment];
        const double upper = breakPoints[segment + 1U];
        if (!(upper > lower)) {
            continue;
        }
        const double midpoint = 0.5 * (lower + upper);
        const double halfLength = 0.5 * (upper - lower);
        double segmentSum = 0.0;
        for (std::size_t nodeIndex = 0U; nodeIndex < gaussLegendreNodes.size(); ++nodeIndex) {
            const double normalizedRadius = midpoint + halfLength * gaussLegendreNodes[nodeIndex];
            segmentSum += gaussLegendreWeights[nodeIndex] * normalizedRadius * integrand(normalizedRadius);
        }
        integralSum += halfLength * segmentSum;
    }
    return integralSum;
}

// Analytical dimensionless bombardment integral of (1 + c * exp(-t / tau)) / (1 + c) over [begin, end] in megayears.
[[nodiscard]] double integrateNormalizedChronologyMegayears(double beginSeconds, double endSeconds) noexcept {
    if (!(endSeconds > beginSeconds)) {
        return 0.0;
    }
    const double safeBegin = std::max(beginSeconds, 0.0);
    const double safeEnd = std::max(endSeconds, safeBegin);
    const double secondsPerMegayear = 1.0e6 * chronology::secondsPerJulianYear;
    const double tauSeconds = earlyBombardmentDecayTimescaleSeconds;
    const double contrast = hadeanToPresentFluxContrastRatio;

    const double linearPartSeconds = safeEnd - safeBegin;
    const double exponentialPartSeconds =
        contrast * tauSeconds * (std::exp(-safeBegin / tauSeconds) - std::exp(-safeEnd / tauSeconds));
    return (linearPartSeconds + exponentialPartSeconds) / ((1.0 + contrast) * secondsPerMegayear);
}

[[nodiscard]] double computeSimpleCraterRimHeightFraction() noexcept {
    constexpr double unitTotalDepth = 1.0;
    const auto evaluateUnitVolume = [&](double candidateRimFraction) noexcept -> double {
        const double candidateExcavation = unitTotalDepth - candidateRimFraction;
        return integrateRadialProfileSegments(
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

double computeSimpleToComplexTransitionDiameterMeters(double surfaceGravityMetersPerSecondSquared) noexcept {
    const double safeGravity = std::clamp(surfaceGravityMetersPerSecondSquared, 0.1, 100.0);
    return simpleToComplexReferenceDiameterMeters * (earthReferenceSurfaceGravityMetersPerSecondSquared / safeGravity);
}

double computeCraterComplexityBlend(double craterDiameterMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    const double transitionDiameter =
        computeSimpleToComplexTransitionDiameterMeters(surfaceGravityMetersPerSecondSquared);
    const double safeDiameter = std::max(craterDiameterMeters, 1.0);
    // log2(safeDiameter / transitionDiameter) <= -0.5 iff safeDiameter^2 <= 0.5 * transitionDiameter^2.
    if (safeDiameter * safeDiameter <= 0.5 * transitionDiameter * transitionDiameter) {
        return 0.0;
    }
    const double logRatio = std::log2(safeDiameter / transitionDiameter);
    return evaluateCubicSmoothstep(-0.5, 1.0, logRatio);
}

VolumeConservingCraterDimensions computeVolumeConservingCraterDimensions(
    double craterDiameterMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    const double safeDiameter = std::max(craterDiameterMeters, 1.0);
    const double transitionDiameter =
        computeSimpleToComplexTransitionDiameterMeters(surfaceGravityMetersPerSecondSquared);
    const double complexityBlend = computeCraterComplexityBlend(safeDiameter, surfaceGravityMetersPerSecondSquared);
    const double peakRingBlend = computePeakRingBlend(safeDiameter);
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

    // Since evaluateFreshCraterRawProfile is strictly affine in rimHeight (with excavation = totalDepth - rimHeight),
    // two quadrature evaluations solve integral(u * deltaH(u) du) == 0 to machine precision (< 1e-13).
    const auto evaluateDimensionlessVolume = [&](double candidateRimHeightMeters) noexcept -> double {
        const double candidateExcavationMeters = totalDepthMeters - candidateRimHeightMeters;
        return integrateRadialProfileSegments(outerMultiple, [&](double normalizedRadius) noexcept -> double {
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

double computeCraterSignedVolumeCubicMeters(const ImpactCraterRecord& crater) noexcept {
    const PreparedObliqueCraterGeometry geometry = prepareObliqueCraterGeometry(crater);
    if (!(geometry.rimRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double dimensionlessIntegral =
        integrateRadialProfileSegments(geometry.outerMultiple, [&](double normalizedRadius) noexcept -> double {
            if (!geometry.isOblique) {
                return evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry,
                                                                      normalizedRadius * geometry.rimRadiusMeters, 0.0)
                    .elevationDeltaMeters;
            }
            // Exact 8-point azimuthal quadrature in elliptical coordinates (u, psi) where dA = a * b * u * du * dpsi
            // == R_rim^2 * u * du * dpsi integrates all harmonics up to degree 3 (1, cos psi, cos 2*psi) identically.
            constexpr std::uint32_t azimuthSampleCount = 8U;
            double azimuthAverage = 0.0;
            for (std::uint32_t sampleIndex = 0U; sampleIndex < azimuthSampleCount; ++sampleIndex) {
                const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(sampleIndex)) /
                                            static_cast<double>(azimuthSampleCount);
                const double downrangeMeters = normalizedRadius * geometry.semiMajorAxisMeters * std::cos(angleRadians);
                const double crossrangeMeters =
                    normalizedRadius * geometry.semiMinorAxisMeters * std::sin(angleRadians);
                azimuthAverage +=
                    evaluateObliqueImpactCraterProfileWithGeometry(crater, geometry, downrangeMeters, crossrangeMeters)
                        .elevationDeltaMeters;
            }
            return azimuthAverage / static_cast<double>(azimuthSampleCount);
        });
    return 2.0 * std::numbers::pi * geometry.rimRadiusMeters * geometry.rimRadiusMeters * dimensionlessIntegral;
}

double integrateBombardmentFluencePerSquareKilometer(double beginSeconds, double endSeconds) noexcept {
    return initialHadeanOneKilometerFluxPerSquareKilometerPerMegayear *
           integrateNormalizedChronologyMegayears(beginSeconds, endSeconds);
}

double integrateExpectedMacroImpactCount(double beginSeconds, double endSeconds, double planetRadiusMeters) noexcept {
    const double safeRadius = std::max(planetRadiusMeters, 1.0);
    const double areaRatio = (4.0 * std::numbers::pi * safeRadius * safeRadius) / earthReferenceSurfaceAreaSquareMeters;
    return initialHadeanMacroImpactsPerMegayearAtEarthArea * areaRatio *
           integrateNormalizedChronologyMegayears(beginSeconds, endSeconds);
}

std::uint64_t advanceDeterministicImpactHash(std::uint64_t value) noexcept {
    std::uint64_t state = value + 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

double hashToUnitOpenClosedDouble(std::uint64_t hashValue) noexcept {
    constexpr double inverseScale = 1.0 / static_cast<double>(1ULL << 53U);
    return (static_cast<double>(hashValue >> 11U) + 0.5) * inverseScale;
}

double samplePowerLawCraterDiameterMeters(double uniformUnitSample, double minimumDiameterMeters,
                                          double maximumDiameterMeters, double differentialExponent) noexcept {
    const double safeUniform = std::clamp(uniformUnitSample, 1.0e-12, 1.0 - 1.0e-12);
    const double cumulativeExponent = std::max(differentialExponent - 1.0, 0.25);
    const double minPower = std::pow(minimumDiameterMeters, -cumulativeExponent);
    const double maxPower = std::pow(maximumDiameterMeters, -cumulativeExponent);
    const double interpolated = minPower + safeUniform * (maxPower - minPower);
    return std::clamp(std::pow(interpolated, -1.0 / cumulativeExponent), minimumDiameterMeters, maximumDiameterMeters);
}

} // namespace derivean::simulation::crustalImpacts
