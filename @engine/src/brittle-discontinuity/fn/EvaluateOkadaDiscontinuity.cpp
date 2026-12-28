#include "brittle-discontinuity/fn/EvaluateOkadaDiscontinuity.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

namespace {

struct OkadaCornerContribution {
    double strikeMeters = 0.0;
    double upDipMeters = 0.0;
    double verticalMeters = 0.0;
};

[[nodiscard]] OkadaCornerContribution evaluateOkadaCornerKernel(double alongStrikeMeters, double alongDipMeters,
                                                                double normalDistanceMeters, double sineDipAngle,
                                                                double cosineDipAngle, double elasticModulusRatio,
                                                                double strikeSlipMeters, double dipSlipMeters,
                                                                double tensileOpeningMeters) noexcept {
    const double strikeSquared = alongStrikeMeters * alongStrikeMeters;
    const double dipSquared = alongDipMeters * alongDipMeters;
    const double normalSquared = normalDistanceMeters * normalDistanceMeters;
    const double radialDistanceMeters = std::sqrt(strikeSquared + dipSquared + normalSquared);
    if (!(radialDistanceMeters > okadaSingularityToleranceMeters)) {
        return OkadaCornerContribution{};
    }

    const double transverseDistanceMeters = std::sqrt(strikeSquared + normalSquared);
    const double horizontalProjectionMeters = alongDipMeters * cosineDipAngle + normalDistanceMeters * sineDipAngle;
    const double depthProjectionMeters = alongDipMeters * sineDipAngle - normalDistanceMeters * cosineDipAngle;

    // Cancellation-free sums R + eta and R + xi when alongDipMeters < 0 or alongStrikeMeters < 0.
    const double radialPlusDipMeters =
        alongDipMeters >= 0.0 ? (radialDistanceMeters + alongDipMeters)
                              : ((strikeSquared + normalSquared) /
                                 std::max(radialDistanceMeters - alongDipMeters, okadaSingularityToleranceMeters));
    const double radialPlusStrikeMeters =
        alongStrikeMeters >= 0.0 ? (radialDistanceMeters + alongStrikeMeters)
                                 : ((dipSquared + normalSquared) / std::max(radialDistanceMeters - alongStrikeMeters,
                                                                            okadaSingularityToleranceMeters));
    const double safeRadialPlusDepthMeters =
        std::max(radialDistanceMeters + depthProjectionMeters, okadaSingularityToleranceMeters);

    const double logRadialPlusDip =
        radialPlusDipMeters > okadaSingularityToleranceMeters
            ? std::log(radialPlusDipMeters)
            : -std::log(std::max(radialDistanceMeters - alongDipMeters, okadaSingularityToleranceMeters));
    const double logRadialPlusDepth = std::log(safeRadialPlusDepthMeters);

    double integralFirst = 0.0;
    double integralSecond = 0.0;
    double integralThird = 0.0;
    double integralFourth = 0.0;
    double integralFifth = 0.0;

    if (std::abs(cosineDipAngle) > verticalDipCosineSwitchThreshold) {
        // Non-vertical plane integrals I_1..I_5 (Okada 1985, Section 3, Eq. 28).
        const double inverseCosine = 1.0 / cosineDipAngle;
        const double tangentDip = sineDipAngle * inverseCosine;
        integralFourth = elasticModulusRatio * inverseCosine * (logRadialPlusDepth - sineDipAngle * logRadialPlusDip);
        const double radialPlusTransverse = radialDistanceMeters + transverseDistanceMeters;
        if (std::abs(alongStrikeMeters) > okadaSingularityToleranceMeters &&
            radialPlusTransverse > okadaSingularityToleranceMeters) {
            const double numerator =
                alongDipMeters * (transverseDistanceMeters + normalDistanceMeters * cosineDipAngle) +
                transverseDistanceMeters * radialPlusTransverse * sineDipAngle;
            const double denominator = alongStrikeMeters * radialPlusTransverse * cosineDipAngle;
            if (std::abs(numerator) > 0.0 || std::abs(denominator) > 0.0) {
                const double signedNumerator = denominator >= 0.0 ? numerator : -numerator;
                integralFifth =
                    elasticModulusRatio * 2.0 * inverseCosine * std::atan2(signedNumerator, std::abs(denominator));
            }
        }
        integralThird = elasticModulusRatio * (horizontalProjectionMeters * inverseCosine / safeRadialPlusDepthMeters -
                                               logRadialPlusDip) +
                        tangentDip * integralFourth;
        integralSecond = -elasticModulusRatio * logRadialPlusDip - integralThird;
        integralFirst = -elasticModulusRatio * (alongStrikeMeters * inverseCosine / safeRadialPlusDepthMeters) -
                        tangentDip * integralFifth;
    } else {
        // Vertical plane limit cos(dip) -> 0 (Okada 1985, Section 3, Eq. 29).
        const double radialPlusDepthSquared = safeRadialPlusDepthMeters * safeRadialPlusDepthMeters;
        integralFirst = -0.5 * elasticModulusRatio * alongStrikeMeters * normalDistanceMeters / radialPlusDepthSquared;
        integralThird = 0.5 * elasticModulusRatio *
                        (alongDipMeters / safeRadialPlusDepthMeters +
                         horizontalProjectionMeters * normalDistanceMeters / radialPlusDepthSquared - logRadialPlusDip);
        integralSecond = -elasticModulusRatio * logRadialPlusDip - integralThird;
        integralFourth = -elasticModulusRatio * normalDistanceMeters / safeRadialPlusDepthMeters;
        integralFifth = -elasticModulusRatio * alongStrikeMeters * sineDipAngle / safeRadialPlusDepthMeters;
    }

    const double solidAngleTerm =
        std::abs(normalDistanceMeters) > okadaSingularityToleranceMeters
            ? std::atan((alongStrikeMeters * alongDipMeters) / (normalDistanceMeters * radialDistanceMeters))
            : 0.0;
    const bool hasSafeRadialPlusDip = radialPlusDipMeters > okadaSingularityToleranceMeters;
    const bool hasSafeRadialPlusStrike = radialPlusStrikeMeters > okadaSingularityToleranceMeters;
    const double inverseRadialTimesPlusDip =
        hasSafeRadialPlusDip ? (1.0 / (radialDistanceMeters * radialPlusDipMeters)) : 0.0;
    const double inverseRadialTimesPlusStrike =
        hasSafeRadialPlusStrike ? (1.0 / (radialDistanceMeters * radialPlusStrikeMeters)) : 0.0;

    const double strikeNormalRatio = alongStrikeMeters * normalDistanceMeters * inverseRadialTimesPlusDip;
    const double normalOverPlusDip = hasSafeRadialPlusDip ? (normalDistanceMeters / radialPlusDipMeters) : 0.0;
    const double horizontalNormalDipRatio =
        horizontalProjectionMeters * normalDistanceMeters * inverseRadialTimesPlusDip;
    const double depthNormalDipRatio = depthProjectionMeters * normalDistanceMeters * inverseRadialTimesPlusDip;
    const double horizontalNormalStrikeRatio =
        horizontalProjectionMeters * normalDistanceMeters * inverseRadialTimesPlusStrike;
    const double depthNormalStrikeRatio = depthProjectionMeters * normalDistanceMeters * inverseRadialTimesPlusStrike;

    constexpr double inverseTwoPi = 1.0 / (2.0 * std::numbers::pi);
    OkadaCornerContribution contribution{};

    // Strike-slip displacement (Okada 1985, Eq. 25).
    if (strikeSlipMeters != 0.0) {
        const double strikeScale = -strikeSlipMeters * inverseTwoPi;
        contribution.strikeMeters += strikeScale * (strikeNormalRatio + solidAngleTerm + integralFirst * sineDipAngle);
        contribution.upDipMeters += strikeScale * (horizontalNormalDipRatio + normalOverPlusDip * cosineDipAngle +
                                                   integralSecond * sineDipAngle);
        contribution.verticalMeters +=
            strikeScale * (depthNormalDipRatio + normalOverPlusDip * sineDipAngle + integralFourth * sineDipAngle);
    }

    // Dip-slip displacement (Okada 1985, Eq. 26).
    if (dipSlipMeters != 0.0) {
        const double dipScale = -dipSlipMeters * inverseTwoPi;
        const double sineCosineDip = sineDipAngle * cosineDipAngle;
        contribution.strikeMeters +=
            dipScale * (normalDistanceMeters / radialDistanceMeters - integralThird * sineCosineDip);
        contribution.upDipMeters +=
            dipScale * (horizontalNormalStrikeRatio + cosineDipAngle * solidAngleTerm - integralFirst * sineCosineDip);
        contribution.verticalMeters +=
            dipScale * (depthNormalStrikeRatio + sineDipAngle * solidAngleTerm - integralFifth * sineCosineDip);
    }

    // Tensile opening displacement (Okada 1985, Eq. 27).
    if (tensileOpeningMeters != 0.0) {
        const double tensileScale = tensileOpeningMeters * inverseTwoPi;
        const double sineSquaredDip = sineDipAngle * sineDipAngle;
        const double normalSquaredDipRatio = normalSquared * inverseRadialTimesPlusDip;
        const double strikeShearAngleDifference = strikeNormalRatio - solidAngleTerm;
        contribution.strikeMeters += tensileScale * (normalSquaredDipRatio - integralThird * sineSquaredDip);
        contribution.upDipMeters +=
            tensileScale *
            (-depthNormalStrikeRatio - sineDipAngle * strikeShearAngleDifference - integralFirst * sineSquaredDip);
        contribution.verticalMeters +=
            tensileScale * (horizontalNormalStrikeRatio + cosineDipAngle * strikeShearAngleDifference -
                            integralFifth * sineSquaredDip);
    }

    return contribution;
}

[[nodiscard]] DiscontinuityDisplacementSample evaluateOkadaCore(
    double strikeCoordinateMeters, double upDipCoordinateMeters, double safeLowerDepthMeters, double sineDipAngle,
    double cosineDipAngle, double strikeLengthMeters, double downDipWidthMeters, double elasticModulusRatio,
    double strikeSlipMeters, double dipSlipMeters, double tensileOpeningMeters) noexcept {
    // Coordinate rotation to dipping plane (Okada 1985, Eq. 30).
    const double rotatedDipCoordinateMeters =
        upDipCoordinateMeters * cosineDipAngle + safeLowerDepthMeters * sineDipAngle;
    const double normalDistanceMeters = upDipCoordinateMeters * sineDipAngle - safeLowerDepthMeters * cosineDipAngle;

    // Chinnery's double-substitution notation f(xi, eta) || (Okada 1985, Eq. 24).
    const OkadaCornerContribution cornerLowerLeft = evaluateOkadaCornerKernel(
        strikeCoordinateMeters, rotatedDipCoordinateMeters, normalDistanceMeters, sineDipAngle, cosineDipAngle,
        elasticModulusRatio, strikeSlipMeters, dipSlipMeters, tensileOpeningMeters);
    const OkadaCornerContribution cornerUpperLeft = evaluateOkadaCornerKernel(
        strikeCoordinateMeters, rotatedDipCoordinateMeters - downDipWidthMeters, normalDistanceMeters, sineDipAngle,
        cosineDipAngle, elasticModulusRatio, strikeSlipMeters, dipSlipMeters, tensileOpeningMeters);
    const OkadaCornerContribution cornerLowerRight = evaluateOkadaCornerKernel(
        strikeCoordinateMeters - strikeLengthMeters, rotatedDipCoordinateMeters, normalDistanceMeters, sineDipAngle,
        cosineDipAngle, elasticModulusRatio, strikeSlipMeters, dipSlipMeters, tensileOpeningMeters);
    const OkadaCornerContribution cornerUpperRight = evaluateOkadaCornerKernel(
        strikeCoordinateMeters - strikeLengthMeters, rotatedDipCoordinateMeters - downDipWidthMeters,
        normalDistanceMeters, sineDipAngle, cosineDipAngle, elasticModulusRatio, strikeSlipMeters, dipSlipMeters,
        tensileOpeningMeters);

    const double strikeDisplacement = cornerLowerLeft.strikeMeters - cornerUpperLeft.strikeMeters -
                                      cornerLowerRight.strikeMeters + cornerUpperRight.strikeMeters;
    const double upDipDisplacement = cornerLowerLeft.upDipMeters - cornerUpperLeft.upDipMeters -
                                     cornerLowerRight.upDipMeters + cornerUpperRight.upDipMeters;
    const double verticalDisplacement = cornerLowerLeft.verticalMeters - cornerUpperLeft.verticalMeters -
                                        cornerLowerRight.verticalMeters + cornerUpperRight.verticalMeters;

    return DiscontinuityDisplacementSample{
        .worldDisplacementMeters = glm::dvec3{strikeDisplacement, upDipDisplacement, verticalDisplacement},
        .strikeDisplacementMeters = strikeDisplacement,
        .upDipHorizontalDisplacementMeters = upDipDisplacement,
        .verticalDisplacementMeters = verticalDisplacement,
        .signedPlaneNormalDistanceMeters = normalDistanceMeters,
        .crushedZoneDamageAddition = 0.0,
    };
}

} // namespace

DiscontinuityDisplacementSample evaluateOkadaHalfSpaceDisplacement(
    double strikeCoordinateMeters, double upDipCoordinateMeters, double lowerEdgeDepthMeters, double dipAngleRadians,
    double strikeLengthMeters, double downDipWidthMeters, double poissonRatio, double strikeSlipMeters,
    double dipSlipMeters, double tensileOpeningMeters) noexcept {
    if (!(strikeLengthMeters > 0.0) || !(downDipWidthMeters > 0.0)) {
        return DiscontinuityDisplacementSample{};
    }
    const double clampedDipRadians = std::clamp(dipAngleRadians, 1.0e-4, 0.5 * std::numbers::pi);
    const double sineDipAngle = std::sin(clampedDipRadians);
    const double cosineDipAngle = std::cos(clampedDipRadians);
    const double safeLowerDepthMeters = std::max(lowerEdgeDepthMeters, downDipWidthMeters * sineDipAngle);
    const double clampedPoissonRatio = std::clamp(poissonRatio, minimumElasticPoissonRatio, maximumElasticPoissonRatio);
    const double elasticModulusRatio = 1.0 - 2.0 * clampedPoissonRatio;
    return evaluateOkadaCore(strikeCoordinateMeters, upDipCoordinateMeters, safeLowerDepthMeters, sineDipAngle,
                             cosineDipAngle, strikeLengthMeters, downDipWidthMeters, elasticModulusRatio,
                             strikeSlipMeters, dipSlipMeters, tensileOpeningMeters);
}

DiscontinuityDisplacementSample evaluateOkadaHalfSpaceDisplacementPrepared(
    const PreparedShearDiscontinuityPlane& preparedPlane, double strikeCoordinateMeters,
    double upDipCoordinateMeters) noexcept {
    if (!preparedPlane.hasValidDimensions) {
        return DiscontinuityDisplacementSample{};
    }
    const ShearDiscontinuityPlane& plane = preparedPlane.plane;
    return evaluateOkadaCore(strikeCoordinateMeters, upDipCoordinateMeters, preparedPlane.safeLowerDepthMeters,
                             preparedPlane.sineDipAngle, preparedPlane.cosineDipAngle, plane.strikeLengthMeters,
                             plane.downDipWidthMeters, preparedPlane.elasticModulusRatio, plane.strikeSlipMeters,
                             plane.dipSlipMeters, plane.tensileOpeningMeters);
}

} // namespace derivean::engine::brittleDiscontinuity
