#include "brittle-discontinuity/BrittleDiscontinuityTests.hpp"

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/fn/EvaluateContinuumFoldsAndIntrusions.hpp"
#include "brittle-discontinuity/fn/EvaluateJointCleavageTensor.hpp"
#include "brittle-discontinuity/fn/EvaluateOkadaDiscontinuity.hpp"
#include "brittle-discontinuity/fn/ShellLatticePrimitives.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::test {

[[nodiscard]] bool verifyBrittleDiscontinuityCrossTileSeam();
[[nodiscard]] bool verifyBrittleDiscontinuityParameterContinuity();

namespace {

using namespace derivean::engine::brittleDiscontinuity;

[[nodiscard]] bool verifyOkadaAnalyticalAndDippingCut() {
    // Okada (1985) Table 2 Case 2 (x = 2, y = 3, d = 4, dip = 70 deg, L = 3, W = 2, nu = 0.25).
    const double dipSeventyRadians = 70.0 * degreesToRadiansFactor;
    const DiscontinuityDisplacementSample strikeCase =
        evaluateOkadaHalfSpaceDisplacement(2.0, 3.0, 4.0, dipSeventyRadians, 3.0, 2.0, 0.25, 1.0, 0.0, 0.0);
    const DiscontinuityDisplacementSample dipCase =
        evaluateOkadaHalfSpaceDisplacement(2.0, 3.0, 4.0, dipSeventyRadians, 3.0, 2.0, 0.25, 0.0, 1.0, 0.0);
    const DiscontinuityDisplacementSample tensileCase =
        evaluateOkadaHalfSpaceDisplacement(2.0, 3.0, 4.0, dipSeventyRadians, 3.0, 2.0, 0.25, 0.0, 0.0, 1.0);

    if (std::abs(strikeCase.strikeDisplacementMeters - (-8.689165e-3)) > 1.0e-5 ||
        std::abs(strikeCase.upDipHorizontalDisplacementMeters - (-4.297582e-3)) > 1.0e-5 ||
        std::abs(strikeCase.verticalDisplacementMeters - (-2.747406e-3)) > 1.0e-5 ||
        std::abs(dipCase.strikeDisplacementMeters - (-4.682349e-3)) > 1.0e-5 ||
        std::abs(dipCase.upDipHorizontalDisplacementMeters - (-3.526727e-2)) > 1.0e-5 ||
        std::abs(dipCase.verticalDisplacementMeters - (-3.563856e-2)) > 1.0e-5 ||
        std::abs(tensileCase.upDipHorizontalDisplacementMeters - 1.056407e-2) > 1.0e-5 ||
        std::abs(tensileCase.verticalDisplacementMeters - 3.214193e-3) > 1.0e-5) {
        std::printf("[BrittleDiscontinuity] FAIL: Okada Table 2 Case 2 mismatch\n");
        return false;
    }

    // Continuous vertical-dip limit (Eq. 28 -> Eq. 29 at cos(dip) -> 0 without cancellation).
    const DiscontinuityDisplacementSample nearlyVertical = evaluateOkadaHalfSpaceDisplacement(
        2.0, 3.0, 4.0, 89.99 * degreesToRadiansFactor, 3.0, 2.0, 0.25, 1.0, 1.0, 1.0);
    const DiscontinuityDisplacementSample exactVertical =
        evaluateOkadaHalfSpaceDisplacement(2.0, 3.0, 4.0, 0.5 * std::numbers::pi, 3.0, 2.0, 0.25, 1.0, 1.0, 1.0);
    if (glm::length(nearlyVertical.worldDisplacementMeters - exactVertical.worldDisplacementMeters) > 3.0e-5) {
        std::printf("[BrittleDiscontinuity] FAIL: Okada vertical-dip limit mismatch\n");
        return false;
    }

    // Exact displacement jump across surface-breaking dipping plane (dip = 45 deg, L = 20 km, W = 10 km).
    const double dipRadians = 45.0 * degreesToRadiansFactor;
    const double strikeLength = 20'000.0;
    const double downDipWidth = 10'000.0;
    const double lowerDepth = downDipWidth * std::sin(dipRadians);
    const double surfaceTraceUpDip = downDipWidth * std::cos(dipRadians);
    const double probeOffsetMeters = 1.0e-3;
    const double strikeSlip = 120.0;
    const double dipSlip = 500.0;
    const DiscontinuityDisplacementSample hangingWall =
        evaluateOkadaHalfSpaceDisplacement(0.5 * strikeLength, surfaceTraceUpDip - probeOffsetMeters, lowerDepth,
                                           dipRadians, strikeLength, downDipWidth, 0.25, strikeSlip, dipSlip, 0.0);
    const DiscontinuityDisplacementSample footWall =
        evaluateOkadaHalfSpaceDisplacement(0.5 * strikeLength, surfaceTraceUpDip + probeOffsetMeters, lowerDepth,
                                           dipRadians, strikeLength, downDipWidth, 0.25, strikeSlip, dipSlip, 0.0);
    const double strikeJump = hangingWall.strikeDisplacementMeters - footWall.strikeDisplacementMeters;
    const double upDipJump = hangingWall.upDipHorizontalDisplacementMeters - footWall.upDipHorizontalDisplacementMeters;
    const double verticalJump = hangingWall.verticalDisplacementMeters - footWall.verticalDisplacementMeters;
    if (std::abs(strikeJump - strikeSlip) > 1.0e-2 || std::abs(upDipJump - dipSlip * std::cos(dipRadians)) > 1.0e-2 ||
        std::abs(verticalJump - dipSlip * std::sin(dipRadians)) > 1.0e-2) {
        std::printf("[BrittleDiscontinuity] FAIL: surface jump (%.3f, %.3f, %.3f)\n", strikeJump, upDipJump,
                    verticalJump);
        return false;
    }

    // Verify 3D dipping plane shifts trace horizontally by deltaZ * cot(dip) across elevation.
    const ShearDiscontinuityPlane dippingPlane{
        .centerOriginDirection = glm::dvec3{0.0, 1.0, 0.0},
        .strikeUnitDirection = glm::dvec3{1.0, 0.0, 0.0},
        .upDipHorizontalUnitDirection = glm::dvec3{0.0, 0.0, 1.0},
        .radialUpUnitDirection = glm::dvec3{0.0, 1.0, 0.0},
        .referenceElevationMeters = 0.0,
        .strikeLengthMeters = strikeLength,
        .downDipWidthMeters = downDipWidth,
        .lowerEdgeDepthMeters = lowerDepth,
        .dipAngleRadians = dipRadians,
        .strikeSlipMeters = 0.0,
        .dipSlipMeters = dipSlip,
        .tensileOpeningMeters = 0.0,
        .poissonRatio = 0.25,
    };
    const double elevationShiftMeters = 400.0;
    const double shiftedTraceUpDipMeters = elevationShiftMeters / std::tan(dipRadians);
    const glm::dvec3 shiftedHangingDirection =
        glm::normalize(glm::dvec3{0.0, referencePlanetRadiusMeters, shiftedTraceUpDipMeters - 1.0});
    const glm::dvec3 shiftedFootDirection =
        glm::normalize(glm::dvec3{0.0, referencePlanetRadiusMeters, shiftedTraceUpDipMeters + 1.0});
    const DiscontinuityDisplacementSample elevatedHanging = evaluateShearDiscontinuityPlaneAtPoint(
        dippingPlane, shiftedHangingDirection, elevationShiftMeters, referencePlanetRadiusMeters);
    const DiscontinuityDisplacementSample elevatedFoot = evaluateShearDiscontinuityPlaneAtPoint(
        dippingPlane, shiftedFootDirection, elevationShiftMeters, referencePlanetRadiusMeters);
    const double elevatedVerticalJump =
        elevatedHanging.verticalDisplacementMeters - elevatedFoot.verticalDisplacementMeters;
    if (std::abs(elevatedVerticalJump - dipSlip * std::sin(dipRadians)) > 1.5) {
        std::printf("[BrittleDiscontinuity] FAIL: 3D dipping plane elevation jump=%.3f\n", elevatedVerticalJump);
        return false;
    }

    // Singularity guard directly on surface trace and corner must remain finite.
    const DiscontinuityDisplacementSample cornerSample = evaluateOkadaHalfSpaceDisplacement(
        0.0, surfaceTraceUpDip, lowerDepth, dipRadians, strikeLength, downDipWidth, 0.25, strikeSlip, dipSlip, 0.0);
    if (!std::isfinite(cornerSample.strikeDisplacementMeters) ||
        !std::isfinite(cornerSample.upDipHorizontalDisplacementMeters) ||
        !std::isfinite(cornerSample.verticalDisplacementMeters)) {
        std::printf("[BrittleDiscontinuity] FAIL: non-finite corner sample\n");
        return false;
    }

    // Far-field O(1 / r^2) dipole decay check.
    const double firstDistance = 100.0 * strikeLength;
    const double secondDistance = 200.0 * strikeLength;
    const DiscontinuityDisplacementSample farFirst =
        evaluateOkadaHalfSpaceDisplacement(0.6 * firstDistance, 0.8 * firstDistance, lowerDepth, dipRadians,
                                           strikeLength, downDipWidth, 0.25, strikeSlip, dipSlip, 0.0);
    const DiscontinuityDisplacementSample farSecond =
        evaluateOkadaHalfSpaceDisplacement(0.6 * secondDistance, 0.8 * secondDistance, lowerDepth, dipRadians,
                                           strikeLength, downDipWidth, 0.25, strikeSlip, dipSlip, 0.0);
    const double firstScaled = glm::length(farFirst.worldDisplacementMeters) * firstDistance * firstDistance;
    const double secondScaled = glm::length(farSecond.worldDisplacementMeters) * secondDistance * secondDistance;
    const double decayRelativeError = std::abs(firstScaled - secondScaled) / std::max(firstScaled, 1.0);
    if (decayRelativeError > 0.02) {
        std::printf("[BrittleDiscontinuity] FAIL: far-field O(1/r^2) error=%.5f\n", decayRelativeError);
        return false;
    }
    return true;
}

[[nodiscard]] bool verifyBiotFoldsIntrusionsAndJointCleavage() {
    // Biot (1961) wavelength scales with thickness and cube root of viscosity contrast.
    const double thinWavelength = evaluateBiotDominantFoldWavelengthMeters(400.0, 24.0);
    const double thickWavelength = evaluateBiotDominantFoldWavelengthMeters(800.0, 24.0);
    const double highContrastWavelength = evaluateBiotDominantFoldWavelengthMeters(400.0, 192.0);
    if (std::abs(thickWavelength / thinWavelength - 2.0) > 1.0e-9 ||
        std::abs(highContrastWavelength / thinWavelength - 2.0) > 1.0e-9) {
        std::printf("[BrittleDiscontinuity] FAIL: Biot wavelength scaling\n");
        return false;
    }

    // Ladeira & Price (1981): linear thin-bed scaling transitioning to thick-bed saturation + conjugate rotation.
    const JointCleavageTensor thinBed = evaluateJointCleavageTensor(0.25, 0.85, 0.0, 0.8, glm::dvec3{0.0, 1.0, 0.0},
                                                                    glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0);
    const JointCleavageTensor mediumBed = evaluateJointCleavageTensor(0.50, 0.85, 0.0, 0.8, glm::dvec3{0.0, 1.0, 0.0},
                                                                      glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0);
    const JointCleavageTensor thickBed = evaluateJointCleavageTensor(60.0, 0.85, 0.0, 0.8, glm::dvec3{0.0, 1.0, 0.0},
                                                                     glm::dvec3{1.0, 0.0, 0.0}, 0.0, 0.0);
    const JointCleavageTensor compressedDamagedBed = evaluateJointCleavageTensor(
        2.0, 0.85, 0.70, 0.8, glm::dvec3{0.0, 1.0, 0.0}, glm::dvec3{1.0, 0.0, 0.0}, 3.0e-15, 0.0);

    const double thinRatio = mediumBed.primaryJointSpacingMeters / thinBed.primaryJointSpacingMeters;
    if (!(thinRatio > 1.85 && thinRatio < 2.01 &&
          thickBed.primaryJointSpacingMeters < maximumAsymptoticJointSpacingMeters &&
          compressedDamagedBed.primaryJointSpacingMeters < mediumBed.primaryJointSpacingMeters &&
          compressedDamagedBed.meanHydraulicApertureMeters > thinBed.meanHydraulicApertureMeters * 10.0 &&
          std::abs(thinBed.conjugateIntersectionAngleRadians - orthogonalJointIntersectionRadians) < 1.0e-9 &&
          compressedDamagedBed.conjugateIntersectionAngleRadians < 65.0 * degreesToRadiansFactor)) {
        std::printf("[BrittleDiscontinuity] FAIL: Ladeira-Price joint tensor invariants\n");
        return false;
    }

    // Extensional regime must produce zero compressional fold warp; zero melt potential gives zero aureole boost.
    TectonicStrainRegimeInput quiescentInput{};
    quiescentInput.signedHorizontalConvergencePerSecond = -2.0e-15;
    quiescentInput.strikeCoherenceFraction = 0.9;
    quiescentInput.meltIntrusionPotentialFraction = 0.0;
    const ContinuumFoldField extensionalFold = evaluateContinuumFoldField(quiescentInput);
    const CrossCuttingIntrusionBody dryIntrusion = evaluateCrossCuttingIntrusionField(quiescentInput);
    if (extensionalFold.stratigraphicVerticalWarpMeters != 0.0 || dryIntrusion.contactCementationBoost != 0.0) {
        std::printf("[BrittleDiscontinuity] FAIL: zero-forcing fold/intrusion guard\n");
        return false;
    }

    // Verify active cross-cutting intrusion aureole cementation elevation near a deterministic shell site.
    const std::uint64_t seed = defaultStructuralSeed ^ intrusionLatticeSeedSalt;
    bool foundActiveAureole = false;
    for (std::int64_t offsetZ = -2; offsetZ <= 2 && !foundActiveAureole; ++offsetZ) {
        for (std::int64_t offsetY = 195; offsetY <= 203 && !foundActiveAureole; ++offsetY) {
            const StructuralShellSite site = evaluateStructuralShellSite(
                0, offsetY, offsetZ, intrusionLatticeSpacingMeters, referencePlanetRadiusMeters, seed);
            if (!site.isOnSphericalShell) {
                continue;
            }
            TectonicStrainRegimeInput intrusionQuery{};
            intrusionQuery.crustMaterialOriginDirection = site.originUnitDirection;
            intrusionQuery.planetRadiusMeters = referencePlanetRadiusMeters;
            intrusionQuery.worldSeed = defaultStructuralSeed;
            intrusionQuery.meltIntrusionPotentialFraction = 0.90;
            const CrossCuttingIntrusionBody body = evaluateCrossCuttingIntrusionField(intrusionQuery);
            if (body.contactCementationBoost > 0.15 && body.intrusionOccupancyFraction > 0.5) {
                foundActiveAureole = true;
            }
        }
    }
    if (!foundActiveAureole) {
        std::printf("[BrittleDiscontinuity] FAIL: expected active cross-cutting intrusion aureole\n");
        return false;
    }
    return true;
}

} // namespace

bool checkBrittleDiscontinuity() {
    return verifyOkadaAnalyticalAndDippingCut() && verifyBrittleDiscontinuityCrossTileSeam() &&
           verifyBiotFoldsIntrusionsAndJointCleavage() && verifyBrittleDiscontinuityParameterContinuity();
}

} // namespace derivean::engine::test
