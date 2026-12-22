#include "crustal-impacts/fn/EvaluateCraterAftermathMorphology.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalImpacts {
namespace detail {

CraterProfileEvaluation evaluateCraterAftermathCore(const ImpactCraterRecord& crater,
                                                    const PreparedObliqueCraterGeometry& geometry,
                                                    double downrangeMeters, double crossrangeMeters,
                                                    double surfaceGravityMetersPerSecondSquared,
                                                    double positiveEjectaVolumeScale, bool elevationOnly) noexcept {
    if (!(geometry.rimRadiusMeters > 0.0) || !(geometry.semiMajorAxisMeters > 0.0) ||
        !(geometry.semiMinorAxisMeters > 0.0)) {
        return {};
    }

    const double inverseSemiMajor = geometry.inverseSemiMajorAxisMeters > 0.0 ? geometry.inverseSemiMajorAxisMeters
                                                                              : (1.0 / geometry.semiMajorAxisMeters);
    const double inverseSemiMinor = geometry.inverseSemiMinorAxisMeters > 0.0 ? geometry.inverseSemiMinorAxisMeters
                                                                              : (1.0 / geometry.semiMinorAxisMeters);
    const double normalizedAlong = downrangeMeters * inverseSemiMajor;
    const double normalizedCross = crossrangeMeters * inverseSemiMinor;
    const double ellipticalNormalizedRadius =
        std::sqrt(normalizedAlong * normalizedAlong + normalizedCross * normalizedCross);
    if (ellipticalNormalizedRadius >= geometry.outerMultiple) {
        return {};
    }

    double cosineAngle = 1.0;
    double sineAngle = 0.0;
    if (ellipticalNormalizedRadius > 1.0e-12) {
        const double inverseRadius = 1.0 / ellipticalNormalizedRadius;
        cosineAngle = normalizedAlong * inverseRadius;
        sineAngle = normalizedCross * inverseRadius;
    }
    return evaluateCraterAftermathCoreAtPolar(crater, geometry, ellipticalNormalizedRadius, cosineAngle, sineAngle,
                                              surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale,
                                              elevationOnly);
}

} // namespace detail

CraterProfileEvaluation evaluateCraterAftermathProfileWithGeometry(
    const ImpactCraterRecord& crater, const PreparedObliqueCraterGeometry& geometry, double downrangeMeters,
    double crossrangeMeters, double surfaceGravityMetersPerSecondSquared, double positiveEjectaVolumeScale,
    bool computeTangentSlopes, bool elevationOnly) noexcept {
    CraterProfileEvaluation profile = detail::evaluateCraterAftermathCore(
        crater, geometry, downrangeMeters, crossrangeMeters, surfaceGravityMetersPerSecondSquared,
        positiveEjectaVolumeScale, elevationOnly);
    if (!computeTangentSlopes ||
        (!elevationOnly && profile.elevationDeltaMeters == 0.0 && profile.brecciaDamageBoost == 0.0 &&
         profile.wallTalusFraction == 0.0 && profile.ejectaThicknessMeters == 0.0 &&
         profile.ejectaRayIntensity == 0.0 && profile.boulderCoverage == 0.0)) {
        profile.downrangeSlopeMetersPerMeter = 0.0;
        profile.crossrangeSlopeMetersPerMeter = 0.0;
        profile.radialSlopeMetersPerMeter = 0.0;
        return profile;
    }

    const double finiteDifferenceStepMeters = std::clamp(1.0e-4 * geometry.rimRadiusMeters, 1.0e-3, 0.05);
    const double inverseTwoSteps = 0.5 / finiteDifferenceStepMeters;
    const double elevationPlusAlong =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters + finiteDifferenceStepMeters,
                                            crossrangeMeters, surfaceGravityMetersPerSecondSquared,
                                            positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;
    const double elevationMinusAlong =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters - finiteDifferenceStepMeters,
                                            crossrangeMeters, surfaceGravityMetersPerSecondSquared,
                                            positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;
    const double elevationPlusCross =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters,
                                            crossrangeMeters + finiteDifferenceStepMeters,
                                            surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;
    const double elevationMinusCross =
        detail::evaluateCraterAftermathCore(crater, geometry, downrangeMeters,
                                            crossrangeMeters - finiteDifferenceStepMeters,
                                            surfaceGravityMetersPerSecondSquared, positiveEjectaVolumeScale, true)
            .elevationDeltaMeters;

    profile.downrangeSlopeMetersPerMeter = (elevationPlusAlong - elevationMinusAlong) * inverseTwoSteps;
    profile.crossrangeSlopeMetersPerMeter = (elevationPlusCross - elevationMinusCross) * inverseTwoSteps;
    const double physicalRadialDistance = std::hypot(downrangeMeters, crossrangeMeters);
    if (physicalRadialDistance > 1.0e-12) {
        profile.radialSlopeMetersPerMeter = (downrangeMeters * profile.downrangeSlopeMetersPerMeter +
                                             crossrangeMeters * profile.crossrangeSlopeMetersPerMeter) /
                                            physicalRadialDistance;
    } else {
        profile.radialSlopeMetersPerMeter = 0.0;
    }
    return profile;
}

} // namespace derivean::simulation::crustalImpacts
