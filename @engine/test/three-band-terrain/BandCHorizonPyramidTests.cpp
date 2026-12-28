#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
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
            const HorizonEnvelopeCell& first = firstCells[cellIndex];
            const HorizonEnvelopeCell& second = secondCells[cellIndex];
            if (floatBits(first.maximumElevationMeters) != floatBits(second.maximumElevationMeters) ||
                floatBits(first.minimumElevationMeters) != floatBits(second.minimumElevationMeters) ||
                floatBits(first.meanElevationMeters) != floatBits(second.meanElevationMeters) ||
                floatBits(first.dominantElevationMeters) != floatBits(second.dominantElevationMeters) ||
                floatBits(first.maximumBreaklineReliefMeters) != floatBits(second.maximumBreaklineReliefMeters) ||
                floatBits(first.signedFeatureCurvatureMeters) != floatBits(second.signedFeatureCurvatureMeters) ||
                floatBits(first.peakOffsetEastMeters) != floatBits(second.peakOffsetEastMeters) ||
                floatBits(first.peakOffsetSouthMeters) != floatBits(second.peakOffsetSouthMeters)) {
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

[[nodiscard]] bool checkSmoothTenDegreePlanarFlankLipschitzStability() {
    const HorizonEnvelopePyramidSpecification specification{
        .centerOriginEastMeters = 0.0,
        .centerOriginSouthMeters = 0.0,
        .baseCellSpacingMeters = 2000.0,
        .baseGridSideCells = 128U,
        .planetRadiusMeters = defaultPlanetaryReferenceRadiusMeters,
    };
    const double slopeTangent = std::tan(10.0 * std::numbers::pi / 180.0);
    const double originMeters = -0.5 * 128.0 * 2000.0;
    std::vector<double> rampElevationsMeters(128U * 128U, 0.0);
    for (std::uint32_t southIndex = 0U; southIndex < 128U; ++southIndex) {
        const double southMeters = originMeters + (static_cast<double>(southIndex) + 0.5) * 2000.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < 128U; ++eastIndex) {
            const double eastMeters = originMeters + (static_cast<double>(eastIndex) + 0.5) * 2000.0;
            rampElevationsMeters[static_cast<std::size_t>(southIndex) * 128U + eastIndex] =
                5000.0 + slopeTangent * (eastMeters * 0.8 + southMeters * 0.6);
        }
    }

    const HorizonEnvelopePyramid rampPyramid = buildHorizonEnvelopePyramid(specification, rampElevationsMeters);
    double maximumPyramidDeviationMeters = 0.0;
    for (std::uint32_t levelIndex = 0U; levelIndex <= 4U; ++levelIndex) {
        const HorizonEnvelopeLevel& level = rampPyramid.levels[levelIndex];
        for (std::uint32_t southIndex = 1U; southIndex + 1U < level.gridSideCells; ++southIndex) {
            for (std::uint32_t eastIndex = 1U; eastIndex + 1U < level.gridSideCells; ++eastIndex) {
                const HorizonEnvelopeCell& cell =
                    level.cells[static_cast<std::size_t>(southIndex) * level.gridSideCells + eastIndex];
                maximumPyramidDeviationMeters =
                    std::max(maximumPyramidDeviationMeters, std::abs(static_cast<double>(cell.dominantElevationMeters) -
                                                                     static_cast<double>(cell.meanElevationMeters)));
            }
        }
    }

    double maximumQueryDeviationMeters = 0.0;
    for (std::uint32_t probeIndex = 0U; probeIndex < 14U; ++probeIndex) {
        const double probeEastMeters = 60000.0 + static_cast<double>(probeIndex) * 3500.0;
        const double expectedMeters = 5000.0 + slopeTangent * (probeEastMeters * 0.8);
        const double sampledMeters =
            sampleRidgePreservingElevationMeters(rampPyramid, probeEastMeters, 0.0, probeEastMeters);
        maximumQueryDeviationMeters = std::max(maximumQueryDeviationMeters, std::abs(sampledMeters - expectedMeters));
    }

    // Verify smooth monotonic CurvedHorizonRingMesh uncurved elevation moving outward along the rising +east slope.
    constexpr std::uint32_t subdivisions = 16U;
    constexpr std::uint32_t radialRings = 8U;
    const CurvedHorizonRingMesh rampRing =
        buildCurvedHorizonRingMesh(rampPyramid, 60000.0, 110000.0, subdivisions, radialRings);
    const std::uint32_t ringPerimeterCount = 4U * subdivisions;
    const std::uint32_t eastMidpointSlot = subdivisions + subdivisions / 2U;
    bool monotonicEastRingSlope = true;
    double previousElevationMeters = -1.0e9;
    for (std::uint32_t ringIndex = 0U; ringIndex <= radialRings; ++ringIndex) {
        const glm::vec3 position =
            rampRing.vertexPositionsMeters[static_cast<std::size_t>(ringIndex) * ringPerimeterCount + eastMidpointSlot];
        const double radialMeters = std::hypot(static_cast<double>(position.x), static_cast<double>(position.z));
        const double uncurvedElevationMeters =
            static_cast<double>(position.y) -
            computeSphericalCurvatureDropMeters(radialMeters, specification.planetRadiusMeters);
        if (ringIndex > 0U && uncurvedElevationMeters <= previousElevationMeters + 50.0) {
            monotonicEastRingSlope = false;
        }
        previousElevationMeters = uncurvedElevationMeters;
    }

    const bool passed =
        maximumPyramidDeviationMeters < 1.0 && maximumQueryDeviationMeters < 1.0 && monotonicEastRingSlope;
    std::printf("[three-band-terrain] Band C 10deg flank | cellDev=%.4f m queryDev=%.4f m monotonicRing=%s\n",
                maximumPyramidDeviationMeters, maximumQueryDeviationMeters, monotonicEastRingSlope ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool checkBandCHorizonEnvelopePyramid() {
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
    std::vector<double> baseElevationsMeters(static_cast<std::size_t>(sideCells) * sideCells, 0.0);
    for (std::uint32_t southIndex = 0U; southIndex < sideCells; ++southIndex) {
        const double southMeters = originMeters + (static_cast<double>(southIndex) + 0.5) * 2000.0;
        for (std::uint32_t eastIndex = 0U; eastIndex < sideCells; ++eastIndex) {
            const double eastMeters = originMeters + (static_cast<double>(eastIndex) + 0.5) * 2000.0;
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

    const double retainedPeakElevationMeters =
        sampleRidgePreservingElevationMeters(fourThreadPyramid, 151000.0, 0.0, 151000.0);
    const HorizonEnvelopeCell coarseRidgeCell = sampleHorizonEnvelopeCell(fourThreadPyramid, 151000.0, 0.0, 3U);
    const double crestRetentionFraction = retainedPeakElevationMeters / 3000.0;
    const double boxFilterMeanRetentionFraction = static_cast<double>(coarseRidgeCell.meanElevationMeters) / 3000.0;

    bool curvatureExact = true;
    for (const double distanceMeters : {60000.0, 150000.0, 220000.0}) {
        const double computedDrop =
            computeSphericalCurvatureDropMeters(distanceMeters, specification.planetRadiusMeters);
        const double referenceDrop = specification.planetRadiusMeters -
                                     std::sqrt(specification.planetRadiusMeters * specification.planetRadiusMeters +
                                               distanceMeters * distanceMeters);
        if (std::abs(computedDrop - referenceDrop) > 1.0e-7) {
            curvatureExact = false;
        }
    }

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

    const HorizonElevationConeSample eastCone =
        evaluateDirectionalHorizonCone(fourThreadPyramid, 0.0, 0.0, 100.0, 0.0, 220000.0);
    const double occludedVisibility = evaluateDistantRidgeShadowVisibility(
        fourThreadPyramid, 0.0, 0.0, 100.0, glm::normalize(glm::dvec3{1.0, 0.001, 0.0}), 220000.0);
    const double illuminatedVisibility = evaluateDistantRidgeShadowVisibility(
        fourThreadPyramid, 0.0, 0.0, 100.0, glm::normalize(glm::dvec3{1.0, 0.030, 0.0}), 220000.0);

    constexpr std::uint32_t innerEdgeSubdivisions = 32U;
    std::vector<double> pinnedSeamElevations(4U * innerEdgeSubdivisions, 420.0);
    const CurvedHorizonRingMesh ringMesh = buildCurvedHorizonRingMesh(fourThreadPyramid, 60000.0, 220000.0,
                                                                      innerEdgeSubdivisions, 12U, pinnedSeamElevations);
    const bool validRingMesh = ringMesh.innerBoundaryVertexCount == 4U * innerEdgeSubdivisions &&
                               ringMesh.vertexPositionsMeters.size() == 13U * 4U * innerEdgeSubdivisions &&
                               ringMesh.triangleIndices.size() == 12U * 4U * innerEdgeSubdivisions * 6U;

    const bool planarFlankStable = checkSmoothTenDegreePlanarFlankLipschitzStability();
    const bool passed = bitwiseDeterministic && crestRetentionFraction > 0.95 &&
                        boxFilterMeanRetentionFraction < 0.25 && curvatureExact && monotonicCones &&
                        eastCone.blockingRidgeElevationMeters > 2900.0f && occludedVisibility < 0.05 &&
                        illuminatedVisibility > 0.95 && validRingMesh && planarFlankStable;
    std::printf("[three-band-terrain] Band C pyramid | build=%.2f ms 1T==4T=%s crest150km=%.1f%% (boxMean=%.1f%%) "
                "curvature=%s monotonic=%s shadowBlocked=%.3f clear=%.3f ringTris=%zu\n",
                buildMilliseconds, bitwiseDeterministic ? "PASS" : "FAIL", crestRetentionFraction * 100.0,
                boxFilterMeanRetentionFraction * 100.0, curvatureExact ? "PASS" : "FAIL",
                monotonicCones ? "PASS" : "FAIL", occludedVisibility, illuminatedVisibility,
                ringMesh.triangleIndices.size() / 3U);
    return passed;
}

} // namespace derivean::engine::test
