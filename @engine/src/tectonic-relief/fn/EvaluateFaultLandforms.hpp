#pragma once

#include "tectonic-relief/constant/TectonicReliefConstants.hpp"
#include "tectonic-relief/fn/SmoothInterpolation.hpp"
#include "tectonic-relief/schema/TectonicEdgeDescriptor.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::tectonicRelief {

struct EdgeLandformEvaluation {
    double elevationOffsetMeters = 0.0;
    double albedoContrastFactor = 0.0;
    double activityWeight = 0.0;
    bool hasOverhang = false;
    double overhangFloorOffsetMeters = 0.0;
    double overhangCeilingOffsetMeters = 0.0;
};

// Smooth C^1 compact bell (1 - s^2)^2 on s in [-1, 1] with exact integral 16/15.
[[nodiscard]] inline double evaluateQuarticBell(double normalizedOffset) noexcept {
    if (std::abs(normalizedOffset) >= 1.0) {
        return 0.0;
    }
    const double oneMinusSquared = 1.0 - normalizedOffset * normalizedOffset;
    return oneMinusSquared * oneMinusSquared;
}

// Single-boundary asymmetric Anderson (~29.5 deg) thrust mountain ridge (---/ /---) with exact zero-mean
// foreland and back-arc flexural basins. Strictly non-periodic (zero corrugated stripes).
[[nodiscard]] inline double evaluateSingleThrustProfile(double normalizedCrossCoordinate) noexcept {
    if (normalizedCrossCoordinate <= -1.0 || normalizedCrossCoordinate >= 1.0) {
        return 0.0;
    }
    if (normalizedCrossCoordinate < -thrustFrontRampWidthFraction) {
        const double moatHalfWidth = 0.5 * (1.0 - thrustFrontRampWidthFraction);
        const double moatCenter = -thrustFrontRampWidthFraction - moatHalfWidth;
        return -thrustForelandMoatDepthRatio *
               evaluateQuarticBell((normalizedCrossCoordinate - moatCenter) / moatHalfWidth);
    }
    if (normalizedCrossCoordinate < 0.0) {
        return evaluateSmoothstepUnit((normalizedCrossCoordinate + thrustFrontRampWidthFraction) /
                                      thrustFrontRampWidthFraction);
    }
    if (normalizedCrossCoordinate < thrustBackSlopeWidthFraction) {
        return evaluateSmoothstepUnit((thrustBackSlopeWidthFraction - normalizedCrossCoordinate) /
                                      thrustBackSlopeWidthFraction);
    }
    const double backBasinHalfWidth = 0.5 * (1.0 - thrustBackSlopeWidthFraction);
    const double backBasinCenter = thrustBackSlopeWidthFraction + backBasinHalfWidth;
    return -thrustBackBasinDepthRatio *
           evaluateQuarticBell((normalizedCrossCoordinate - backBasinCenter) / backBasinHalfWidth);
}

// Single-boundary terraced Anderson (~60.5 deg) normal-fault rift valley (---\ /---) with exact zero-mean
// flanking flexural horst shoulders (Weissel & Karner 1989). Strictly zero overhangs and zero periodicity.
[[nodiscard]] inline double evaluateSingleRiftProfile(double normalizedAbsoluteCrossCoordinate) noexcept {
    if (normalizedAbsoluteCrossCoordinate >= 1.0) {
        return 0.0;
    }
    if (normalizedAbsoluteCrossCoordinate <= 0.14) {
        return -1.0;
    }
    if (normalizedAbsoluteCrossCoordinate < 0.22) {
        return -1.0 + 0.55 * evaluateSmoothstepUnit((normalizedAbsoluteCrossCoordinate - 0.14) / 0.08);
    }
    if (normalizedAbsoluteCrossCoordinate <= 0.30) {
        return -0.45;
    }
    if (normalizedAbsoluteCrossCoordinate < 0.40) {
        return -0.45 + 0.45 * evaluateSmoothstepUnit((normalizedAbsoluteCrossCoordinate - 0.30) / 0.10);
    }
    return riftHorstCompensationRatio * evaluateQuarticBell((normalizedAbsoluteCrossCoordinate - 0.70) / 0.30);
}

// Single-boundary vertical (90 deg) strike-slip shear corridor (---| |---) with exact zero-mean pressure ridges.
[[nodiscard]] inline double evaluateSingleStrikeSlipProfile(double normalizedAbsoluteCrossCoordinate) noexcept {
    if (normalizedAbsoluteCrossCoordinate >= 0.80) {
        return 0.0;
    }
    if (normalizedAbsoluteCrossCoordinate < 0.20) {
        return -evaluateQuarticBell(normalizedAbsoluteCrossCoordinate / 0.20);
    }
    return strikeSlipPressureRidgeCompensationRatio *
           evaluateQuarticBell((normalizedAbsoluteCrossCoordinate - 0.50) / 0.30);
}

[[nodiscard]] inline double evaluateEdgeArcBowOffsetMeters(const TectonicEdgeDescriptor& descriptor,
                                                           double alongMeters) noexcept {
    const double normalizedAlong = alongMeters / std::max(descriptor.halfLengthMeters, 1.0);
    return descriptor.arcBowMeters * evaluateQuarticBell(normalizedAlong);
}

// Evaluates a single curved edge-aligned tectonic landform along a finite Voronoi boundary arc.
// Overhangs are applied in a second pass once multi-edge junction clearance is known, guaranteeing 100% anchoring.
[[nodiscard]] inline EdgeLandformEvaluation evaluateSingleEdgeLandform(const TectonicEdgeDescriptor& descriptor,
                                                                       double alongMeters,
                                                                       double signedCrossMeters) noexcept {
    EdgeLandformEvaluation result{};
    if (!(descriptor.ridgeAmplitudeMeters > 1.0) || !(descriptor.outerHalfWidthMeters > 1.0) ||
        !(descriptor.halfLengthMeters > 1.0)) {
        return result;
    }

    const double curvedCrossMeters = signedCrossMeters - evaluateEdgeArcBowOffsetMeters(descriptor, alongMeters);
    const double absoluteCrossMeters = std::abs(curvedCrossMeters);
    if (absoluteCrossMeters >= descriptor.outerHalfWidthMeters) {
        return result;
    }

    const double excessStartMeters = std::max(0.0, -descriptor.halfLengthMeters - alongMeters);
    const double excessEndMeters = std::max(0.0, alongMeters - descriptor.halfLengthMeters);
    const double endFalloffSpanMeters = connectedJunctionEndFalloffRatio * descriptor.outerHalfWidthMeters;

    double alongMask = 1.0;
    double localAmplitudeMeters = descriptor.ridgeAmplitudeMeters;
    if (excessStartMeters > 0.0) {
        if (!descriptor.startConnected || excessStartMeters >= endFalloffSpanMeters) {
            return result;
        }
        alongMask = 1.0 - evaluateSmoothstepUnit(excessStartMeters / endFalloffSpanMeters);
        localAmplitudeMeters = descriptor.startVertexAmplitudeMeters;
    } else if (excessEndMeters > 0.0) {
        if (!descriptor.endConnected || excessEndMeters >= endFalloffSpanMeters) {
            return result;
        }
        alongMask = 1.0 - evaluateSmoothstepUnit(excessEndMeters / endFalloffSpanMeters);
        localAmplitudeMeters = descriptor.endVertexAmplitudeMeters;
    } else {
        const double freeEndTaperMeters =
            std::min(0.45 * descriptor.halfLengthMeters, 1.25 * descriptor.outerHalfWidthMeters);
        if (!descriptor.startConnected) {
            alongMask *= evaluateSmoothstepUnit((alongMeters + descriptor.halfLengthMeters) / freeEndTaperMeters);
        }
        if (!descriptor.endConnected) {
            alongMask *= evaluateSmoothstepUnit((descriptor.halfLengthMeters - alongMeters) / freeEndTaperMeters);
        }
        const double normalizedAlong = alongMeters / descriptor.halfLengthMeters;
        if (normalizedAlong < 0.0 && descriptor.startConnected) {
            localAmplitudeMeters =
                interpolateLinear(descriptor.ridgeAmplitudeMeters, descriptor.startVertexAmplitudeMeters,
                                  evaluateSmoothstepUnit(-normalizedAlong));
        } else if (normalizedAlong > 0.0 && descriptor.endConnected) {
            localAmplitudeMeters =
                interpolateLinear(descriptor.ridgeAmplitudeMeters, descriptor.endVertexAmplitudeMeters,
                                  evaluateSmoothstepUnit(normalizedAlong));
        }
    }
    if (!(alongMask > 1.0e-6)) {
        return result;
    }

    const double normalizedCross = curvedCrossMeters / descriptor.outerHalfWidthMeters;
    const double normalizedAbsoluteCross = absoluteCrossMeters / descriptor.outerHalfWidthMeters;

    double normalizedProfile = 0.0;
    using simulation::crustalTectonics::FaultRegime;
    if (descriptor.dominantRegime == FaultRegime::thrust) {
        normalizedProfile = evaluateSingleThrustProfile(normalizedCross);
    } else if (descriptor.dominantRegime == FaultRegime::normal) {
        normalizedProfile = evaluateSingleRiftProfile(normalizedAbsoluteCross);
    } else if (descriptor.dominantRegime == FaultRegime::strikeSlip) {
        normalizedProfile = evaluateSingleStrikeSlipProfile(normalizedAbsoluteCross);
    }

    const double crossActivity = 1.0 - evaluateSmoothstepUnit(normalizedAbsoluteCross);
    result.activityWeight = alongMask * crossActivity;
    result.elevationOffsetMeters = localAmplitudeMeters * alongMask * normalizedProfile;
    result.albedoContrastFactor = std::clamp(alongMask * normalizedProfile, -1.0, 1.0);
    return result;
}

// Applies a 100% bedrock-anchored 3D cantilevered Anderson thrust overhang outcrop at the active front thrust scarp.
// Across the ENTIRE overhang footprint [0, effectiveOverhangWidth), the top roof elevation is ALWAYS raised
// continuously from solid bedrock (including the root zone 0 < d < d_min where no cavity is carved), mathematically
// preventing detached floating roof voxels at any grid orientation.
inline void applyAnchoredThrustOverhang(const TectonicEdgeDescriptor& descriptor, double alongMeters,
                                        double signedCrossMeters, double junctionClearanceFactor,
                                        double& totalElevationOffsetMeters, bool& hasOverhang,
                                        double& overhangFloorOffsetMeters,
                                        double& overhangCeilingOffsetMeters) noexcept {
    if (descriptor.dominantRegime != simulation::crustalTectonics::FaultRegime::thrust ||
        !(descriptor.thrustOverhangWidthMeters > 0.0) || !(junctionClearanceFactor > 0.0)) {
        return;
    }

    const double alongArch = evaluateQuarticBell(alongMeters / thrustOverhangOutcropHalfLengthMeters);
    if (!(alongArch > 1.0e-4)) {
        return;
    }
    const double effectiveOverhangWidth = descriptor.thrustOverhangWidthMeters * alongArch * junctionClearanceFactor;
    const double lobeScale = evaluateSmoothstepUnit(effectiveOverhangWidth / overhangLobeRampWidthMeters);
    if (!(effectiveOverhangWidth > 0.0) || !(lobeScale > 1.0e-4)) {
        return;
    }

    const double curvedCrossMeters = signedCrossMeters - evaluateEdgeArcBowOffsetMeters(descriptor, alongMeters);
    const double contactCrossMeters = -thrustFrontRampWidthFraction * descriptor.outerHalfWidthMeters;
    const double distanceIntoFootwallMeters = contactCrossMeters - curvedCrossMeters;
    if (distanceIntoFootwallMeters <= -overhangBackMergeWidthMeters ||
        distanceIntoFootwallMeters >= effectiveOverhangWidth) {
        return;
    }

    const double mouthCeilingMeters = effectiveOverhangWidth * descriptor.faultDipTangent;
    const double noseHeightAboveFootwall = mouthCeilingMeters + overhangNoseRoofThicknessMeters * lobeScale;
    const double rootHeightAboveFootwall = noseHeightAboveFootwall + overhangRootExtraHeightMeters * lobeScale;

    if (distanceIntoFootwallMeters <= 0.0) {
        // Solid bedrock cliff shoulder behind the overhang root merging smoothly into the rising thrust ramp.
        const double backFraction = (-distanceIntoFootwallMeters) / overhangBackMergeWidthMeters;
        totalElevationOffsetMeters += rootHeightAboveFootwall * (1.0 - evaluateSmoothstepUnit(backFraction));
        return;
    }

    const double footwallElevation = totalElevationOffsetMeters;
    const double noseFraction = distanceIntoFootwallMeters / effectiveOverhangWidth;
    const double cantileveredRoofAboveFloor =
        interpolateLinear(rootHeightAboveFootwall, noseHeightAboveFootwall, evaluateSmoothstepUnit(noseFraction));

    // ALWAYS raise the cantilevered rock top across the entire [0, effectiveOverhangWidth) footprint so the
    // root zone (0 < d < minimumOpening / tan(dip)) stays 100% solid rock welding the roof into the cliff.
    totalElevationOffsetMeters = footwallElevation + cantileveredRoofAboveFloor;

    const double ceilingHeightAboveFloor = distanceIntoFootwallMeters * descriptor.faultDipTangent;
    if (ceilingHeightAboveFloor >= minimumOverhangOpeningMeters &&
        cantileveredRoofAboveFloor >= ceilingHeightAboveFloor + minimumOverhangRoofThicknessMeters) {
        hasOverhang = true;
        overhangFloorOffsetMeters = footwallElevation;
        overhangCeilingOffsetMeters = footwallElevation + ceilingHeightAboveFloor;
    }
}

} // namespace derivean::engine::tectonicRelief
