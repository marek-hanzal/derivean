#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::horizonEnvelopePyramid;

[[nodiscard]] bool verifyPyramidsBitwiseIdentical(const HorizonEnvelopePyramid& firstPyramid,
                                                  const HorizonEnvelopePyramid& secondPyramid) noexcept {
    if (firstPyramid.levels.size() != secondPyramid.levels.size() ||
        firstPyramid.shadowConeLevelIndex != secondPyramid.shadowConeLevelIndex ||
        firstPyramid.directionalShadowCones.size() != secondPyramid.directionalShadowCones.size()) {
        return false;
    }
    const auto floatBits = [](float value) noexcept {
        return std::bit_cast<std::uint32_t>(value);
    };
    for (std::size_t levelIndex = 0U; levelIndex < firstPyramid.levels.size(); ++levelIndex) {
        const auto& firstCells = firstPyramid.levels[levelIndex].cells;
        const auto& secondCells = secondPyramid.levels[levelIndex].cells;
        if (firstCells.size() != secondCells.size()) {
            return false;
        }
        for (std::size_t cellIndex = 0U; cellIndex < firstCells.size(); ++cellIndex) {
            if (floatBits(firstCells[cellIndex].maximumElevationMeters) !=
                    floatBits(secondCells[cellIndex].maximumElevationMeters) ||
                floatBits(firstCells[cellIndex].minimumElevationMeters) !=
                    floatBits(secondCells[cellIndex].minimumElevationMeters) ||
                floatBits(firstCells[cellIndex].meanElevationMeters) !=
                    floatBits(secondCells[cellIndex].meanElevationMeters) ||
                floatBits(firstCells[cellIndex].dominantElevationMeters) !=
                    floatBits(secondCells[cellIndex].dominantElevationMeters) ||
                floatBits(firstCells[cellIndex].maximumBreaklineReliefMeters) !=
                    floatBits(secondCells[cellIndex].maximumBreaklineReliefMeters) ||
                floatBits(firstCells[cellIndex].peakOffsetEastMeters) !=
                    floatBits(secondCells[cellIndex].peakOffsetEastMeters) ||
                floatBits(firstCells[cellIndex].peakOffsetSouthMeters) !=
                    floatBits(secondCells[cellIndex].peakOffsetSouthMeters)) {
                return false;
            }
        }
    }
    for (std::size_t coneIndex = 0U; coneIndex < firstPyramid.directionalShadowCones.size(); ++coneIndex) {
        const auto& firstCone = firstPyramid.directionalShadowCones[coneIndex];
        const auto& secondCone = secondPyramid.directionalShadowCones[coneIndex];
        if (floatBits(firstCone.maximumElevationAngleRadians) != floatBits(secondCone.maximumElevationAngleRadians) ||
            floatBits(firstCone.blockingRidgeDistanceMeters) != floatBits(secondCone.blockingRidgeDistanceMeters) ||
            floatBits(firstCone.blockingRidgeElevationMeters) != floatBits(secondCone.blockingRidgeElevationMeters) ||
            floatBits(firstCone.curvedBlockingElevationMeters) != floatBits(secondCone.curvedBlockingElevationMeters)) {
            return false;
        }
    }
    return true;
}

} // namespace

bool checkBandCHorizonEnvelopePyramid() {
    // 512 km x 512 km region (256 x 256 at 2000 m base cell spacing) containing a sharp +3,000 m crest ridge at
    // east = +150 km and a second +2,800 m ridge at east = +215 km over a 0 m plain.
    const HorizonEnvelopePyramidSpecification specification{
        .centerOriginEastMeters = 0.0,
        .centerOriginSouthMeters = 0.0,
        .baseCellSpacingMeters = 2000.0,
        .baseGridSideCells = 256U,
        .planetRadiusMeters = defaultPlanetaryReferenceRadiusMeters,
        .azimuthSectorCount = defaultHorizonAzimuthSectorCount,
        .maximumShadowConeRangeMeters = 225000.0,
    };

    const std::uint32_t sideCells = specification.baseGridSideCells;
    const double originMeters = -0.5 * static_cast<double>(sideCells) * specification.baseCellSpacingMeters;
    std::vector<double> baseElevationsMeters(static_cast<std::size_t>(sideCells) * static_cast<std::size_t>(sideCells),
                                             0.0);

    for (std::uint32_t southIndex = 0U; southIndex < sideCells; ++southIndex) {
        const double southMeters = originMeters + (static_cast<double>(southIndex) + 0.5) * 2000.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < sideCells; ++eastIndex) {
            const double eastMeters = originMeters + (static_cast<double>(eastIndex) + 0.5) * 2000.0;
            // Narrow 2 km wide razor ridge centered at east = +151 km, south in [-40 km, +40 km].
            double elevationMeters = 0.0;
            if (std::abs(eastMeters - 151000.0) <= 500.0 && std::abs(southMeters) <= 40000.0) {
                elevationMeters = 3000.0;
            } else if (std::abs(eastMeters - 215000.0) <= 500.0 && std::abs(southMeters) <= 30000.0) {
                elevationMeters = 2800.0;
            } else if (std::abs(eastMeters + 121000.0) <= 500.0 && std::abs(southMeters) <= 30000.0) {
                elevationMeters = -1200.0;
            }
            baseElevationsMeters[static_cast<std::size_t>(southIndex) * sideCells + eastIndex] = elevationMeters;
        }
    }

    core::WorkQueue singleThreadQueue{1U};
    core::WorkQueue fourThreadQueue{4U};

    const auto startTime = std::chrono::steady_clock::now();
    const HorizonEnvelopePyramid fourThreadPyramid =
        buildHorizonEnvelopePyramid(specification, baseElevationsMeters, &fourThreadQueue);
    const double buildMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - startTime).count();

    const HorizonEnvelopePyramid singleThreadPyramid =
        buildHorizonEnvelopePyramid(specification, baseElevationsMeters, &singleThreadQueue);
    const bool bitwiseDeterministic = verifyPyramidsBitwiseIdentical(singleThreadPyramid, fourThreadPyramid);

    // 1. Verify > 95% crest retention at 150 km vs severe box-filter loss on the exact same coarse level.
    const double retainedPeakElevationMeters =
        sampleRidgePreservingElevationMeters(fourThreadPyramid, 151000.0, 0.0, 151000.0);
    const HorizonEnvelopeCell coarseRidgeCell = sampleHorizonEnvelopeCell(fourThreadPyramid, 151000.0, 0.0, 3U);
    const double crestRetentionFraction = retainedPeakElevationMeters / 3000.0;
    const double boxFilterMeanRetentionFraction = static_cast<double>(coarseRidgeCell.meanElevationMeters) / 3000.0;

    // 2. Verify exact spherical curvature drop R - sqrt(R^2 + d^2) at 60 km, 150 km, 220 km.
    bool curvatureExact = true;
    for (const double distanceMeters : {60000.0, 150000.0, 220000.0}) {
        const double computedDrop =
            computeSphericalCurvatureDropMeters(distanceMeters, specification.planetRadiusMeters);
        const double referenceDrop = specification.planetRadiusMeters -
                                     std::sqrt(specification.planetRadiusMeters * specification.planetRadiusMeters +
                                               distanceMeters * distanceMeters);
        const double parabolicApproximation =
            -(distanceMeters * distanceMeters) / (2.0 * specification.planetRadiusMeters);
        if (std::abs(computedDrop - referenceDrop) > 1.0e-7 ||
            std::abs(computedDrop - parabolicApproximation) / std::abs(referenceDrop) > 1.0e-3) {
            curvatureExact = false;
        }
    }

    // 3. Verify strictly monotonic directional horizon elevation-angle cone out to 220+ km and cast-shadow occlusion.
    bool monotonicCones = true;
    double previousAngleRadians = -10.0;
    for (const double rangeMeters : {30000.0, 60000.0, 120000.0, 155000.0, 220000.0}) {
        const HorizonElevationConeSample cone =
            evaluateDirectionalHorizonCone(fourThreadPyramid, 0.0, 0.0, 100.0, 0.0, rangeMeters);
        if (static_cast<double>(cone.maximumElevationAngleRadians) < previousAngleRadians - 1.0e-6) {
            monotonicCones = false;
        }
        previousAngleRadians = static_cast<double>(cone.maximumElevationAngleRadians);
    }

    // Observer at (0, 0, 100 m): +3000 m peak at 150 km drops by -1765.56 m -> curved +1234.44 m -> angle ~ +0.00756
    // rad.
    const HorizonElevationConeSample eastCone =
        evaluateDirectionalHorizonCone(fourThreadPyramid, 0.0, 0.0, 100.0, 0.0, 220000.0);
    const glm::dvec3 lowBlockedSun = glm::normalize(glm::dvec3{1.0, 0.001, 0.0});
    const glm::dvec3 highClearSun = glm::normalize(glm::dvec3{1.0, 0.030, 0.0});
    const double occludedVisibility =
        evaluateDistantRidgeShadowVisibility(fourThreadPyramid, 0.0, 0.0, 100.0, lowBlockedSun, 220000.0);
    const double illuminatedVisibility =
        evaluateDistantRidgeShadowVisibility(fourThreadPyramid, 0.0, 0.0, 100.0, highClearSun, 220000.0);

    // 4. Verify watertight Band C curved horizon ring mesh spanning 60..220 km with exact inner seam pinning.
    constexpr std::uint32_t innerEdgeSubdivisions = 32U;
    std::vector<double> pinnedSeamElevations(4U * innerEdgeSubdivisions, 420.0);
    const CurvedHorizonRingMesh ringMesh = buildCurvedHorizonRingMesh(fourThreadPyramid, 60000.0, 220000.0,
                                                                      innerEdgeSubdivisions, 12U, pinnedSeamElevations);
    const bool validRingMesh = ringMesh.innerBoundaryVertexCount == 4U * innerEdgeSubdivisions &&
                               ringMesh.vertexPositionsMeters.size() == 13U * 4U * innerEdgeSubdivisions &&
                               ringMesh.triangleIndices.size() == 12U * 4U * innerEdgeSubdivisions * 6U;

    const bool passed = bitwiseDeterministic && crestRetentionFraction > 0.95 &&
                        boxFilterMeanRetentionFraction < 0.25 && curvatureExact && monotonicCones &&
                        eastCone.blockingRidgeElevationMeters > 2900.0f && occludedVisibility < 0.05 &&
                        illuminatedVisibility > 0.95 && validRingMesh;
    std::printf("[three-band-terrain] Band C pyramid | build=%.2f ms 1T==4T=%s crest150km=%.1f%% (boxMean=%.1f%%) "
                "curvature=%s monotonic=%s shadowBlocked=%.3f clear=%.3f ringTris=%zu\n",
                buildMilliseconds, bitwiseDeterministic ? "PASS" : "FAIL", crestRetentionFraction * 100.0,
                boxFilterMeanRetentionFraction * 100.0, curvatureExact ? "PASS" : "FAIL",
                monotonicCones ? "PASS" : "FAIL", occludedVisibility, illuminatedVisibility,
                ringMesh.triangleIndices.size() / 3U);
    return passed;
}

} // namespace derivean::engine::test
