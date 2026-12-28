#include "brittle-discontinuity/fn/EvaluateOkadaDiscontinuity.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::brittleDiscontinuity {

DiscontinuityDisplacementSample evaluatePreparedShearDiscontinuityPlaneAtPoint(
    const PreparedShearDiscontinuityPlane& preparedPlane, const glm::dvec3& queryUnitDirection,
    double queryElevationMeters, double safePlanetRadiusMeters) noexcept {
    const ShearDiscontinuityPlane& discontinuityPlane = preparedPlane.plane;
    const glm::dvec3 chordOffsetMeters =
        (queryUnitDirection - preparedPlane.centerUnitDirection) * safePlanetRadiusMeters;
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

    // Project elevation along the dipping plane so the 3D discontinuity surface maintains exact dipAngleRadians across
    // deep terrain relief while reducing identically to Okada (1985) at verticalOffsetMeters == 0.
    const double dipProjectedUpDipMeters =
        centeredUpDipOffsetMeters - verticalOffsetMeters * preparedPlane.cotangentDipAngle;
    const double okadaStrikeCoordinateMeters = centeredStrikeOffsetMeters + preparedPlane.halfStrikeLengthMeters;
    const double okadaUpDipCoordinateMeters = dipProjectedUpDipMeters + preparedPlane.downDipWidthCosineMeters;

    DiscontinuityDisplacementSample localSample = evaluateOkadaHalfSpaceDisplacementPrepared(
        preparedPlane, okadaStrikeCoordinateMeters, okadaUpDipCoordinateMeters);

    localSample.strikeDisplacementMeters *= envelopeWeight;
    localSample.upDipHorizontalDisplacementMeters *= envelopeWeight;
    localSample.verticalDisplacementMeters *= envelopeWeight;
    localSample.worldDisplacementMeters =
        discontinuityPlane.strikeUnitDirection * localSample.strikeDisplacementMeters +
        discontinuityPlane.upDipHorizontalUnitDirection * localSample.upDipHorizontalDisplacementMeters +
        discontinuityPlane.radialUpUnitDirection * localSample.verticalDisplacementMeters;

    // Localized crushed-zone brittle damage halo along the finite discontinuity plane.
    const double absoluteNormalDistanceMeters = std::abs(localSample.signedPlaneNormalDistanceMeters);
    const double absoluteStrikeDistanceMeters = std::abs(centeredStrikeOffsetMeters);
    if (absoluteNormalDistanceMeters < preparedPlane.haloSupportHalfWidthMeters &&
        absoluteStrikeDistanceMeters < preparedPlane.strikeHaloCutoffMeters) {
        const double normalProfile =
            evaluateFlatTopCompactEnvelope(absoluteNormalDistanceMeters, preparedPlane.normalHaloPlateauMeters,
                                           preparedPlane.haloSupportHalfWidthMeters);
        const double alongStrikeProfile = evaluateFlatTopCompactEnvelope(
            absoluteStrikeDistanceMeters, preparedPlane.strikeHaloPlateauMeters, preparedPlane.strikeHaloCutoffMeters);
        localSample.crushedZoneDamageAddition = std::clamp(
            envelopeWeight * discontinuityPlane.crushedZonePeakDamageFraction * normalProfile * alongStrikeProfile, 0.0,
            maximumCrushedZoneDamageAddition);
    }

    return localSample;
}

DiscontinuityDisplacementSample evaluateShearDiscontinuityPlaneAtPoint(
    const ShearDiscontinuityPlane& discontinuityPlane, const glm::dvec3& queryOriginDirection,
    double queryElevationMeters, double planetRadiusMeters) noexcept {
    const double safeRadiusMeters = std::max(planetRadiusMeters, minimumPlanetRadiusMeters);
    const glm::dvec3 queryUnitDirection =
        normalizeDirectionOrFallback(queryOriginDirection, discontinuityPlane.centerOriginDirection);
    const PreparedShearDiscontinuityPlane preparedPlane = prepareShearDiscontinuityPlane(discontinuityPlane);
    return evaluatePreparedShearDiscontinuityPlaneAtPoint(preparedPlane, queryUnitDirection, queryElevationMeters,
                                                          safeRadiusMeters);
}

} // namespace derivean::engine::brittleDiscontinuity
