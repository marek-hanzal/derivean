#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "horizon-envelope-pyramid/constant/HorizonEnvelopeConstants.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::breaklineMeshlets;
using namespace derivean::engine::horizonEnvelopePyramid;

[[nodiscard]] double evaluateNonFlatMountainRidgeElevationMeters(double eastMeters, double southMeters) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    return 1'200.0 + 900.0 * std::sin(twoPi * eastMeters / 18'000.0) * std::cos(twoPi * southMeters / 24'000.0) +
           0.015 * eastMeters;
}

[[nodiscard]] bool verifySteepCurvedScarpOutwardWinding(double planetRadiusMeters,
                                                        std::size_t& tiltedCliffTriangleCountOut) {
    constexpr std::uint32_t gridSide = 128U;
    constexpr double outerHalfExtentMeters = 262'144.0;
    const double cellSpacingMeters = (2.0 * outerHalfExtentMeters) / static_cast<double>(gridSide);
    const double originMeters = -outerHalfExtentMeters;
    std::vector<double> elevationsMeters(static_cast<std::size_t>(gridSide) * gridSide, 200.0);
    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const double eastMeters = originMeters + (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters;
            double elevationMeters = 200.0;
            if (eastMeters >= 175'000.0 && eastMeters <= 210'000.0) {
                elevationMeters = 9'500.0;
            } else if (eastMeters >= 230'000.0) {
                elevationMeters = 4'600.0;
            }
            elevationsMeters[static_cast<std::size_t>(southIndex) * gridSide + eastIndex] = elevationMeters;
        }
    }

    const HorizonEnvelopePyramidSpecification specification{
        .centerOriginEastMeters = 0.0,
        .centerOriginSouthMeters = 0.0,
        .baseCellSpacingMeters = cellSpacingMeters,
        .baseGridSideCells = gridSide,
        .planetRadiusMeters = planetRadiusMeters,
    };
    const HorizonEnvelopePyramid pyramid = buildHorizonEnvelopePyramid(specification, elevationsMeters);
    // Dense 96-ring band across 204..216 km tests steep outward-facing scarp triangles whose slope s > R / d so
    // chart-origin faceNormal.y turns negative while true outward dot(faceNormal, localRadialOutward) stays positive.
    const CurvedHorizonRingMesh ringMesh = buildCurvedHorizonRingMesh(pyramid, 204'000.0, 216'000.0, 64U, 96U);
    if (ringMesh.triangleIndices.size() < 3U) {
        return false;
    }

    std::size_t invertedWindingCount = 0U;
    tiltedCliffTriangleCountOut = 0U;
    for (std::size_t offset = 0U; offset + 2U < ringMesh.triangleIndices.size(); offset += 3U) {
        const glm::dvec3 vertexZero = glm::dvec3(ringMesh.vertexPositionsMeters[ringMesh.triangleIndices[offset]]);
        const glm::dvec3 vertexOne = glm::dvec3(ringMesh.vertexPositionsMeters[ringMesh.triangleIndices[offset + 1U]]);
        const glm::dvec3 vertexTwo = glm::dvec3(ringMesh.vertexPositionsMeters[ringMesh.triangleIndices[offset + 2U]]);
        const glm::dvec3 faceNormal = glm::cross(vertexOne - vertexZero, vertexTwo - vertexZero);
        const glm::dvec3 centroidMeters = (vertexZero + vertexOne + vertexTwo) / 3.0;
        const glm::dvec3 localRadialOutward =
            glm::normalize(glm::dvec3{centroidMeters.x, centroidMeters.y + planetRadiusMeters, centroidMeters.z});
        if (glm::dot(faceNormal, localRadialOutward) <= 0.0) {
            ++invertedWindingCount;
        }
        if (faceNormal.y < 0.0) {
            ++tiltedCliffTriangleCountOut;
        }
    }
    return invertedWindingCount == 0U;
}

[[nodiscard]] bool verifyNonFlatRidgeBandBCSeamPinning(double& maximumInnerSeamErrorMetersOut,
                                                       double& maximumOuterSeamErrorMetersOut) {
    constexpr double planetRadiusMeters = defaultPlanetaryReferenceRadiusMeters;
    constexpr double innerHalfExtentMeters = defaultHorizonInnerRadiusMeters;
    constexpr double outerHalfExtentMeters = defaultHorizonOuterRadiusMeters;
    constexpr std::uint32_t innerSubdivisions = 128U;
    constexpr std::uint32_t radialRings = 24U;
    constexpr std::uint32_t gridSide = 128U;
    const double cellSpacingMeters = (2.0 * outerHalfExtentMeters) / static_cast<double>(gridSide);

    // Anchor Band C at (0, 0) while simulating a drifted observer at (+24 km, -18 km) inside the 32 km threshold.
    std::vector<double> baseElevationsMeters(static_cast<std::size_t>(gridSide) * gridSide, 0.0);
    for (std::uint32_t southIndex = 0U; southIndex < gridSide; ++southIndex) {
        const double southMeters = -outerHalfExtentMeters + (static_cast<double>(southIndex) + 0.5) * cellSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < gridSide; ++eastIndex) {
            const double eastMeters =
                -outerHalfExtentMeters + (static_cast<double>(eastIndex) + 0.5) * cellSpacingMeters;
            baseElevationsMeters[static_cast<std::size_t>(southIndex) * gridSide + eastIndex] =
                evaluateNonFlatMountainRidgeElevationMeters(eastMeters, southMeters);
        }
    }
    const HorizonEnvelopePyramid pyramid = buildHorizonEnvelopePyramid(
        HorizonEnvelopePyramidSpecification{
            .centerOriginEastMeters = 0.0,
            .centerOriginSouthMeters = 0.0,
            .baseCellSpacingMeters = cellSpacingMeters,
            .baseGridSideCells = gridSide,
            .planetRadiusMeters = planetRadiusMeters,
        },
        baseElevationsMeters);

    constexpr std::uint32_t perimeterCount = 4U * innerSubdivisions;
    std::vector<double> innerBoundaryElevations(perimeterCount, 0.0);
    std::vector<double> outerBoundaryElevations(perimeterCount, 0.0);
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        const glm::dvec2 innerPoint =
            evaluateHorizonSquarePerimeterPoint(0.0, 0.0, innerHalfExtentMeters, perimeterIndex, innerSubdivisions);
        const glm::dvec2 outerPoint =
            evaluateHorizonSquarePerimeterPoint(0.0, 0.0, outerHalfExtentMeters, perimeterIndex, innerSubdivisions);
        innerBoundaryElevations[perimeterIndex] =
            evaluateNonFlatMountainRidgeElevationMeters(innerPoint.x, innerPoint.y);
        outerBoundaryElevations[perimeterIndex] =
            evaluateNonFlatMountainRidgeElevationMeters(outerPoint.x, outerPoint.y);
    }

    const CurvedHorizonRingMesh ringMesh =
        buildCurvedHorizonRingMesh(pyramid, innerHalfExtentMeters, outerHalfExtentMeters, innerSubdivisions,
                                   radialRings, innerBoundaryElevations, outerBoundaryElevations);

    // Compile a Band B meshlet adjacent to the east inner seam with conformal 2x east border spacing matching the
    // Band C inner perimeter vertex pitch.
    const double innerPerimeterSpacingMeters = (2.0 * innerHalfExtentMeters) / static_cast<double>(innerSubdivisions);
    const double bandBNodeSpacingMeters = 0.5 * innerPerimeterSpacingMeters;
    const double bandBTileEdgeMeters = 16.0 * bandBNodeSpacingMeters;
    StratifiedReliefTileInput tileInput{
        .gridPointCountEast = 17U,
        .gridPointCountSouth = 17U,
        .originEastMeters = innerHalfExtentMeters - bandBTileEdgeMeters,
        .originSouthMeters = -0.5 * bandBTileEdgeMeters,
        .nodeSpacingMeters = bandBNodeSpacingMeters,
    };
    tileInput.surfaceElevationMeters.resize(17U * 17U, 0.0);
    tileInput.shearDiscontinuityDisplacementMeters.resize(17U * 17U, 0.0);
    tileInput.drainageAccumulationSquareMeters.resize(17U * 17U, 0.0);
    for (std::uint32_t southIndex = 0U; southIndex < 17U; ++southIndex) {
        const double southMeters =
            tileInput.originSouthMeters + static_cast<double>(southIndex) * bandBNodeSpacingMeters;
        for (std::uint32_t eastIndex = 0U; eastIndex < 17U; ++eastIndex) {
            const double eastMeters =
                tileInput.originEastMeters + static_cast<double>(eastIndex) * bandBNodeSpacingMeters;
            tileInput.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 17U + eastIndex] =
                evaluateNonFlatMountainRidgeElevationMeters(eastMeters, southMeters);
        }
    }
    BreaklineMeshletCompileOptions compileOptions{};
    compileOptions.boundaryStitch.eastBorderStepCells = 2U;
    const BreaklineAlignedMeshlet bandBTile = compileBreaklineAlignedMeshlet(tileInput, compileOptions);

    maximumInnerSeamErrorMetersOut = 0.0;
    std::size_t matchedEastSeamVertices = 0U;
    for (const BreaklineMeshletVertex& vertex : bandBTile.vertices) {
        if (std::abs(static_cast<double>(vertex.positionMeters.x) - innerHalfExtentMeters) > 1.0e-3) {
            continue;
        }
        const glm::dvec3 bandBGnomonic = projectChartPointGnomonicSphereMeters(
            static_cast<double>(vertex.positionMeters.x), static_cast<double>(vertex.positionMeters.y),
            static_cast<double>(vertex.positionMeters.z), planetRadiusMeters);
        double nearestDistanceMeters = 1.0e9;
        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
            const glm::dvec3 ringPoint = glm::dvec3(ringMesh.vertexPositionsMeters[perimeterIndex]);
            nearestDistanceMeters = std::min(nearestDistanceMeters, glm::length(bandBGnomonic - ringPoint));
        }
        maximumInnerSeamErrorMetersOut = std::max(maximumInnerSeamErrorMetersOut, nearestDistanceMeters);
        ++matchedEastSeamVertices;
    }

    maximumOuterSeamErrorMetersOut = 0.0;
    const std::size_t outerRingStart = static_cast<std::size_t>(radialRings) * perimeterCount;
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        const double actualElevation =
            static_cast<double>(ringMesh.uncurvedEnvelopeElevationsMeters[outerRingStart + perimeterIndex]);
        maximumOuterSeamErrorMetersOut = std::max(maximumOuterSeamErrorMetersOut,
                                                  std::abs(actualElevation - outerBoundaryElevations[perimeterIndex]));
    }
    return matchedEastSeamVertices == 9U && maximumInnerSeamErrorMetersOut < 2.0e-2 &&
           maximumOuterSeamErrorMetersOut < 1.0e-2;
}

[[nodiscard]] bool verifyCanonicalThreeBandBoundaryDefaults() noexcept {
    using namespace derivean::engine::analyticalContouring;
    using namespace derivean::engine::surfaceVolumetricTerrain;
    using namespace derivean::engine::threeBandTerrain;
    const CompiledStratigraphicShellBlock defaultShell{};
    const HorizonEnvelopePyramidSpecification defaultPyramid{};
    const bool bandAMatches =
        defaultBandAMaximumReachMeters == volumetricTerrainCutoffRadiusMeters &&
        defaultBandAMaximumReachMeters == canonicalBandAMaximumDistanceMeters &&
        static_cast<double>(defaultBandAMaximumDistanceMeters) == canonicalBandAMaximumDistanceMeters &&
        defaultShell.shellDepthAndTransitionMeters.y == defaultBandAMaximumDistanceMeters;
    const bool bandBMatches =
        static_cast<double>(defaultBandBNearTransitionEndMeters) == canonicalBandBNearTransitionEndMeters &&
        static_cast<double>(defaultBandBFarTransitionStartMeters) == canonicalBandBFarTransitionStartMeters &&
        static_cast<double>(defaultBandBMaximumDistanceMeters) == canonicalBandBMaximumDistanceMeters &&
        defaultShell.shellDepthAndTransitionMeters.z == defaultBandBNearTransitionEndMeters &&
        defaultShell.shellDepthAndTransitionMeters.w == defaultBandBFarTransitionStartMeters &&
        defaultShell.farTransitionAndElevationBoundsMeters.x == defaultBandBMaximumDistanceMeters;
    const bool bandCMatches = defaultHorizonInnerRadiusMeters == canonicalBandBMaximumDistanceMeters &&
                              defaultHorizonOuterRadiusMeters == canonicalBandCOuterHalfExtentMeters &&
                              defaultPyramid.maximumShadowConeRangeMeters == canonicalBandCOuterHalfExtentMeters &&
                              computeAdaptiveBandCOuterHalfExtentMeters(defaultPlanetaryReferenceRadiusMeters, 0.0) >=
                                  canonicalBandCOuterHalfExtentMeters &&
                              computeAdaptiveBandCOuterHalfExtentMeters(defaultPlanetaryReferenceRadiusMeters,
                                                                        25'000.0) > canonicalBandCOuterHalfExtentMeters;
    return bandAMatches && bandBMatches && bandCMatches;
}

} // namespace

bool checkBandBCReviewRegressions() {
    std::size_t earthTiltedTriangles = 0U;
    std::size_t moonTiltedTriangles = 0U;
    const bool earthWindingOk =
        verifySteepCurvedScarpOutwardWinding(defaultPlanetaryReferenceRadiusMeters, earthTiltedTriangles);
    const bool moonWindingOk = verifySteepCurvedScarpOutwardWinding(450'000.0, moonTiltedTriangles);

    double innerSeamErrorMeters = 0.0;
    double outerSeamErrorMeters = 0.0;
    const bool seamPinningOk = verifyNonFlatRidgeBandBCSeamPinning(innerSeamErrorMeters, outerSeamErrorMeters);
    const bool boundaryDefaultsOk = verifyCanonicalThreeBandBoundaryDefaults();
    const bool passed = earthWindingOk && moonWindingOk && (earthTiltedTriangles + moonTiltedTriangles > 0U) &&
                        seamPinningOk && boundaryDefaultsOk;
    std::printf("[three-band-terrain] Band B/C review | earthWinding=%s moonWinding=%s tiltedCliffTris=%zu "
                "ridgeSeamErr=(inner=%.4fm,outer=%.4fm) canonicalBounds=%s\n",
                earthWindingOk ? "PASS" : "FAIL", moonWindingOk ? "PASS" : "FAIL",
                earthTiltedTriangles + moonTiltedTriangles, innerSeamErrorMeters, outerSeamErrorMeters,
                boundaryDefaultsOk ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::engine::test
