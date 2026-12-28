#include "brittle-discontinuity/fn/EvaluateOkadaDiscontinuity.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

DiscontinuityDisplacementSample evaluateShearDiscontinuityPlaneAtPoint(
    const ShearDiscontinuityPlane& discontinuityPlane, const glm::dvec3& queryOriginDirection,
    double queryElevationMeters, double planetRadiusMeters) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryUnitDirection =
        normalizeDirectionOrFallback(queryOriginDirection, discontinuityPlane.centerOriginDirection);
    const glm::dvec3 centerUnitDirection =
        normalizeDirectionOrFallback(discontinuityPlane.centerOriginDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 chordOffsetMeters = (queryUnitDirection - centerUnitDirection) * safeRadiusMeters;
    const double chordDistanceMeters = glm::length(chordOffsetMeters);

    const double envelopeWeight =
        evaluateFlatTopCompactEnvelope(chordDistanceMeters, discontinuityPlane.supportPlateauRadiusMeters,
                                       discontinuityPlane.supportCutoffRadiusMeters);
    if (!(envelopeWeight > 0.0)) {
        return DiscontinuityDisplacementSample{};
    }

    const double centeredStrikeOffsetMeters = glm::dot(chordOffsetMeters, discontinuityPlane.strikeUnitDirection);
    const double centeredUpDipOffsetMeters =
        glm::dot(chordOffsetMeters, discontinuityPlane.upDipHorizontalUnitDirection);
    const double verticalOffsetMeters = queryElevationMeters - discontinuityPlane.referenceElevationMeters;

    const double clampedDipRadians = std::clamp(discontinuityPlane.dipAngleRadians, 1.0e-4, 0.5 * std::numbers::pi);
    const double sineDipAngle = std::sin(clampedDipRadians);
    const double cosineDipAngle = std::cos(clampedDipRadians);
    const double cotangentDipAngle = cosineDipAngle / sineDipAngle;

    // Project elevation along the dipping plane so the 3D discontinuity surface maintains exact dipAngleRadians across
    // deep terrain relief while reducing identically to Okada (1985) at verticalOffsetMeters == 0.
    const double dipProjectedUpDipMeters = centeredUpDipOffsetMeters - verticalOffsetMeters * cotangentDipAngle;
    const double okadaStrikeCoordinateMeters = centeredStrikeOffsetMeters + 0.5 * discontinuityPlane.strikeLengthMeters;
    const double okadaUpDipCoordinateMeters =
        dipProjectedUpDipMeters + discontinuityPlane.downDipWidthMeters * cosineDipAngle;

    DiscontinuityDisplacementSample localSample = evaluateOkadaHalfSpaceDisplacement(
        okadaStrikeCoordinateMeters, okadaUpDipCoordinateMeters, discontinuityPlane.lowerEdgeDepthMeters,
        clampedDipRadians, discontinuityPlane.strikeLengthMeters, discontinuityPlane.downDipWidthMeters,
        discontinuityPlane.poissonRatio, discontinuityPlane.strikeSlipMeters, discontinuityPlane.dipSlipMeters,
        discontinuityPlane.tensileOpeningMeters);

    localSample.strikeDisplacementMeters *= envelopeWeight;
    localSample.upDipHorizontalDisplacementMeters *= envelopeWeight;
    localSample.verticalDisplacementMeters *= envelopeWeight;
    localSample.worldDisplacementMeters =
        discontinuityPlane.strikeUnitDirection * localSample.strikeDisplacementMeters +
        discontinuityPlane.upDipHorizontalUnitDirection * localSample.upDipHorizontalDisplacementMeters +
        discontinuityPlane.radialUpUnitDirection * localSample.verticalDisplacementMeters;

    // Localized crushed-zone brittle damage halo along the finite discontinuity plane.
    const double halfStrikeLengthMeters = 0.5 * discontinuityPlane.strikeLengthMeters;
    const double haloSupportHalfWidthMeters =
        std::max(discontinuityPlane.crushedZoneHalfWidthMeters, 1.0) * crushedZoneSupportWidthMultiplier;
    const double absoluteNormalDistanceMeters = std::abs(localSample.signedPlaneNormalDistanceMeters);
    const double absoluteStrikeDistanceMeters = std::abs(centeredStrikeOffsetMeters);
    if (absoluteNormalDistanceMeters < haloSupportHalfWidthMeters &&
        absoluteStrikeDistanceMeters < halfStrikeLengthMeters + haloSupportHalfWidthMeters) {
        const double normalProfile = evaluateFlatTopCompactEnvelope(
            absoluteNormalDistanceMeters, 0.25 * discontinuityPlane.crushedZoneHalfWidthMeters,
            haloSupportHalfWidthMeters);
        const double alongStrikeProfile = evaluateFlatTopCompactEnvelope(
            absoluteStrikeDistanceMeters, std::max(0.0, halfStrikeLengthMeters - haloSupportHalfWidthMeters),
            halfStrikeLengthMeters + haloSupportHalfWidthMeters);
        localSample.crushedZoneDamageAddition = std::clamp(
            envelopeWeight * discontinuityPlane.crushedZonePeakDamageFraction * normalProfile * alongStrikeProfile, 0.0,
            maximumCrushedZoneDamageAddition);
    }

    return localSample;
}

} // namespace derivean::engine::brittleDiscontinuity
