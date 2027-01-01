#include "multiscale-field/fn/EvaluatePreservedImpactBasin.hpp"

#include "multiscale-field/constant/MultiscaleFieldConstants.hpp"
#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"
#include "vector/fn/SphericalGeometry.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>

namespace derivean::engine::multiscaleField {
namespace {

struct EquiangularCubeFaceAxes {
    core::Vector3Double normalAxis{};
    core::Vector3Double coordinateAxisU{};
    core::Vector3Double coordinateAxisV{};
};

constexpr std::array<EquiangularCubeFaceAxes, 6U> cubeFaceAxesTable{{
    {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}},
    {{-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}},
    {{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}},
    {{0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}},
    {{0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
    {{0.0, 0.0, -1.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}},
}};

[[nodiscard]] std::uint32_t selectDominantCubeFace(const core::Vector3Double& unitNormal) noexcept {
    const double absoluteX = std::abs(unitNormal.coordinateX);
    const double absoluteY = std::abs(unitNormal.coordinateY);
    const double absoluteZ = std::abs(unitNormal.coordinateZ);
    if (absoluteX >= absoluteY && absoluteX >= absoluteZ) {
        return unitNormal.coordinateX >= 0.0 ? 0U : 1U;
    }
    if (absoluteY >= absoluteZ) {
        return unitNormal.coordinateY >= 0.0 ? 2U : 3U;
    }
    return unitNormal.coordinateZ >= 0.0 ? 4U : 5U;
}

[[nodiscard]] double computeCrustalStabilityPreservationFactor(const PlanetaryTruthSample& planetaryTruthSample,
                                                               double orogenicBeltEnvelope) noexcept {
    const double waterDepthMeters = detail::sanitizeNonNegativeScalar(planetaryTruthSample.waterDepthMeters);
    const double elevationAboveSeaLevelMeters =
        detail::sanitizeFiniteScalar(planetaryTruthSample.elevationAboveSeaLevelMeters, 0.0);
    const double crustalThicknessMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.crustalThicknessMeters);
    const double tectonicStrainRate = std::abs(detail::sanitizeFiniteScalar(planetaryTruthSample.tectonicStrainRate));
    const double surfaceSlopeTangent = detail::sanitizeNonNegativeScalar(planetaryTruthSample.surfaceSlopeTangent);
    const double annualPrecipitationMeters =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.annualPrecipitationMeters);
    const double surfaceRunoffIntensity =
        detail::sanitizeNonNegativeScalar(planetaryTruthSample.surfaceRunoffIntensity);
    const double sanitizedOrogeny = detail::sanitizeUnitScalar(orogenicBeltEnvelope);

    const double drySurfaceGate = 1.0 - detail::evaluateSmoothStep(0.2, 5.0, waterDepthMeters);
    const double subaerialElevationGate = detail::evaluateSmoothStep(0.0, 80.0, elevationAboveSeaLevelMeters);
    const double continentalCrustGate = detail::evaluateSmoothStep(18'000.0, 26'000.0, crustalThicknessMeters);
    const double lowOrogenyGate = 1.0 - detail::evaluateSmoothStep(0.12, 0.42, sanitizedOrogeny);
    const double lowStrainGate = 1.0 - detail::evaluateSmoothStep(3.0e-16, 1.4e-15, tectonicStrainRate);
    const double lowSlopeGate = 1.0 - detail::evaluateSmoothStep(0.045, 0.12, surfaceSlopeTangent);
    const double lowPrecipitationGate = 1.0 - detail::evaluateSmoothStep(0.28, 0.72, annualPrecipitationMeters);
    const double lowRunoffGate = 1.0 - detail::evaluateSmoothStep(0.12, 0.42, surfaceRunoffIntensity);

    return drySurfaceGate * subaerialElevationGate * continentalCrustGate * lowOrogenyGate * lowStrainGate *
           lowSlopeGate * lowPrecipitationGate * lowRunoffGate;
}

[[nodiscard]] std::uint64_t hashCubeSphereCell(std::uint32_t cubeFaceIndex, std::uint32_t cellIndexU,
                                               std::uint32_t cellIndexV, std::uint64_t planetSeed) noexcept {
    const std::uint64_t faceKey = static_cast<std::uint64_t>(cubeFaceIndex) * 0x9E3779B97F4A7C15ULL;
    const std::uint64_t coordinateKeyU = static_cast<std::uint64_t>(cellIndexU) * 0xD6E8FEB86659FD93ULL;
    const std::uint64_t coordinateKeyV = static_cast<std::uint64_t>(cellIndexV) * 0xA5A3564E27F8862DULL;
    return detail::mixDeterministicSeedBits(planetSeed ^ regionalPreservedImpactBasinSalt ^ faceKey ^
                                            (coordinateKeyU << 1U) ^ (coordinateKeyV << 2U));
}

} // namespace

// Rare preserved impact basins on arid, tectonically quiescent continental shields via O(1) equiangular cubed-sphere
// cell hashing (Melosh 1989 Ch. 6 & 8; Putman & Lin 2007 §3.1; docs/credits.md). Every basin lies strictly inside its
// owning cell with > 2 km edge clearance on Earth, guaranteeing zero overlap and C^2 continuity across all seams.
PreservedImpactBasinSample evaluatePreservedImpactBasin(const PlanetaryTruthSample& planetaryTruthSample,
                                                        const core::Vector3Double& surfacePointMeters,
                                                        const core::Vector3Double& unitSphereDirection,
                                                        double orogenicBeltEnvelope,
                                                        std::uint64_t planetSeed) noexcept {
    const double preservationFactor =
        computeCrustalStabilityPreservationFactor(planetaryTruthSample, orogenicBeltEnvelope);
    if (!(preservationFactor > 0.0)) {
        return PreservedImpactBasinSample{};
    }

    const core::Vector3Double unitNormal = detail::resolveSurfaceUnitNormal(unitSphereDirection, surfacePointMeters);
    const double rawRadiusMeters =
        core::finitePosition(surfacePointMeters) ? core::computeVectorLength(surfacePointMeters) : 0.0;
    const double sphereRadiusMeters =
        (std::isfinite(rawRadiusMeters) && rawRadiusMeters > 1.0) ? rawRadiusMeters : referencePlanetRadiusMeters;

    const double desiredCellsPerFace =
        std::round((0.5 * std::numbers::pi * sphereRadiusMeters) / preservedImpactBasinTargetCellWidthMeters);
    const auto cellsPerCubeFace = static_cast<std::uint32_t>(
        std::clamp(desiredCellsPerFace, static_cast<double>(preservedImpactBasinMinimumCellsPerCubeFace),
                   static_cast<double>(preservedImpactBasinMaximumCellsPerCubeFace)));
    const double cellsPerFaceDouble = static_cast<double>(cellsPerCubeFace);

    const std::uint32_t cubeFaceIndex = selectDominantCubeFace(unitNormal);
    const EquiangularCubeFaceAxes& faceAxes = cubeFaceAxesTable[cubeFaceIndex];
    const double normalComponent = std::max(core::computeDotProduct(faceAxes.normalAxis, unitNormal), 1.0e-12);
    constexpr double fourOverPi = 4.0 / std::numbers::pi;
    const double faceCoordinateU = std::clamp(
        fourOverPi * std::atan(core::computeDotProduct(faceAxes.coordinateAxisU, unitNormal) / normalComponent), -1.0,
        1.0);
    const double faceCoordinateV = std::clamp(
        fourOverPi * std::atan(core::computeDotProduct(faceAxes.coordinateAxisV, unitNormal) / normalComponent), -1.0,
        1.0);

    const auto cellIndexU = static_cast<std::uint32_t>(
        std::clamp(std::floor(0.5 * (faceCoordinateU + 1.0) * cellsPerFaceDouble), 0.0, cellsPerFaceDouble - 1.0));
    const auto cellIndexV = static_cast<std::uint32_t>(
        std::clamp(std::floor(0.5 * (faceCoordinateV + 1.0) * cellsPerFaceDouble), 0.0, cellsPerFaceDouble - 1.0));

    const std::uint64_t occupancyHash = hashCubeSphereCell(cubeFaceIndex, cellIndexU, cellIndexV, planetSeed);
    if (detail::convertHashToUnit(occupancyHash) >= preservedImpactBasinCellOccupancyProbability) {
        return PreservedImpactBasinSample{};
    }

    const std::uint64_t jitterHashU = detail::mixDeterministicSeedBits(occupancyHash ^ 0x517CC1B727220A95ULL);
    const std::uint64_t jitterHashV = detail::mixDeterministicSeedBits(jitterHashU ^ 0x2545F4914F6CDD1DULL);
    const std::uint64_t radiusHash = detail::mixDeterministicSeedBits(jitterHashV ^ 0x94D049BB133111EBULL);

    const double jitterSpan = 1.0 - 2.0 * preservedImpactBasinCellEdgeMarginFraction;
    const double cellLocalU =
        preservedImpactBasinCellEdgeMarginFraction + jitterSpan * detail::convertHashToUnit(jitterHashU);
    const double cellLocalV =
        preservedImpactBasinCellEdgeMarginFraction + jitterSpan * detail::convertHashToUnit(jitterHashV);
    const double centerFaceU = -1.0 + 2.0 * (static_cast<double>(cellIndexU) + cellLocalU) / cellsPerFaceDouble;
    const double centerFaceV = -1.0 + 2.0 * (static_cast<double>(cellIndexV) + cellLocalV) / cellsPerFaceDouble;

    constexpr double quarterPi = 0.25 * std::numbers::pi;
    const core::Vector3Double unnormalizedCenter = core::addVectors(
        faceAxes.normalAxis,
        core::addVectors(core::scaleVector(faceAxes.coordinateAxisU, std::tan(centerFaceU * quarterPi)),
                         core::scaleVector(faceAxes.coordinateAxisV, std::tan(centerFaceV * quarterPi))));
    const core::Vector3Double basinCenterUnit = core::normalizeVector(unnormalizedCenter);

    const double radiusUniformSample = detail::convertHashToUnit(radiusHash);
    const double powerLawWeight = radiusUniformSample * std::sqrt(radiusUniformSample);
    const double unclampedRadiusMeters =
        preservedImpactBasinMinimumRadiusMeters +
        (preservedImpactBasinMaximumRadiusMeters - preservedImpactBasinMinimumRadiusMeters) * powerLawWeight;

    // Exact worst-case equiangular cube-corner metric factor sqrt(2/3) guarantees unconditional single-cell
    // containment.
    constexpr double cornerMetricScale = 0.8164965809277260; // sqrt(2/3)
    const double nominalCellArcMeters = (0.5 * std::numbers::pi * sphereRadiusMeters) / cellsPerFaceDouble;
    const double maximumContainedRadiusMeters = preservedImpactBasinEdgeSafetyScale * cornerMetricScale *
                                                preservedImpactBasinCellEdgeMarginFraction * nominalCellArcMeters;
    const double basinRadiusMeters = std::min(unclampedRadiusMeters, maximumContainedRadiusMeters);
    if (!(basinRadiusMeters > 1.0)) {
        return PreservedImpactBasinSample{};
    }

    const double radialDistanceMeters =
        core::computeGreatCircleArcLengthMeters(unitNormal, basinCenterUnit, sphereRadiusMeters);
    if (!(radialDistanceMeters < basinRadiusMeters)) {
        return PreservedImpactBasinSample{};
    }

    const double radialNormalized = std::clamp(radialDistanceMeters / basinRadiusMeters, 0.0, 1.0);
    double radialEnvelope = 1.0;
    if (radialNormalized > preservedImpactBasinFlatTopRadialFraction) {
        const double transitionFraction = std::clamp((radialNormalized - preservedImpactBasinFlatTopRadialFraction) /
                                                         (1.0 - preservedImpactBasinFlatTopRadialFraction),
                                                     0.0, 1.0);
        const double quinticStep = transitionFraction * transitionFraction * transitionFraction *
                                   (transitionFraction * (transitionFraction * 6.0 - 15.0) + 10.0);
        radialEnvelope = 1.0 - quinticStep;
    }

    const double basinWeight = std::clamp(preservationFactor * radialEnvelope, 0.0, 1.0);
    if (!(basinWeight > 0.0)) {
        return PreservedImpactBasinSample{};
    }

    // Full-precision tangent vector pointing from basin center toward query point in meters, orthogonal to unitNormal.
    const core::Vector3Double chordFromCenter = core::subtractVectors(unitNormal, basinCenterUnit);
    const core::Vector3Double tangentFromCenterRaw = core::subtractVectors(
        chordFromCenter, core::scaleVector(unitNormal, core::computeDotProduct(chordFromCenter, unitNormal)));
    const double tangentLength = core::computeVectorLength(tangentFromCenterRaw);
    const core::Vector3Double offsetTangent =
        tangentLength > 1.0e-12 ? core::scaleVector(tangentFromCenterRaw, radialDistanceMeters / tangentLength)
                                : core::Vector3Double{0.0, 0.0, 0.0};

    return PreservedImpactBasinSample{
        .preservedImpactBasinWeight = basinWeight,
        .preservedImpactBasinRadiusMeters = basinRadiusMeters,
        .preservedImpactBasinRadialNormalized = radialNormalized,
        .preservedImpactBasinOffsetTangent = offsetTangent,
    };
}

} // namespace derivean::engine::multiscaleField
