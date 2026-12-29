#include "three-band-terrain/ThreeBandTerrainTests.hpp"

#include "breakline-meshlets/constant/ThreeBandTerrainBoundaryConstants.hpp"
#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCoreChecks.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <vector>

namespace derivean::engine::test {

bool checkBandABAnalyticalVolumeCoupling() {
    using namespace derivean::engine::breaklineMeshlets;
    using namespace derivean::engine::horizonEnvelopePyramid;
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::surfaceVolumetricTerrain;
    using namespace derivean::engine::test::volumetricCoreChecks;
    using namespace derivean::engine::test::volumetricFixtures;

    const SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    const auto planetary = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                        .baseElevationMeters = 120.0,
                                                                        .eastSlopeGradient = 0.0,
                                                                        .coarseSiliciclasticMeters = 220.0f,
                                                                        .fineSiliciclasticMeters = 140.0f,
                                                                        .lithificationFraction = 0.90f,
                                                                    });

    // 1. Verify Band A reaches 3,072 m with coarse 256 m bricks while preserving analytical multi-span overhang ceiling
    // normals on a 16 m brick and emitting zero synthetic terraces on a smooth bare single-span hillside.
    auto tileCache = std::make_shared<stratifiedContinuum::StratifiedMatterVolumeTileCache>();
    tileCache->registerMutableTile(buildOverhangTestStratifiedTile(explorer, 120.0, 124.0, 128.0));
    const SurfaceRelief relief{
        .planetaryCells = planetary,
        .stratifiedContinuumCache = tileCache,
        .baseRevision = 1U,
        .revision = 1U,
    };

    const VolumetricTerrainColumnGrid coarseGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *planetary, testEarthRadiusMeters, -16, -16, 16U, &relief);
    double minimumCeilingNormalY = 1.0;
    double maximumCeilingErrorMeters = 0.0;
    std::uint32_t overhangCeilingTriangleCount = 0U;
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(coarseGrid)) {
        const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(coarseGrid, key);
        for (const VolumetricTerrainVertex& vertex : mesh.vertices) {
            if (vertex.unitNormal.y < -0.5f) {
                minimumCeilingNormalY = std::min(minimumCeilingNormalY, static_cast<double>(vertex.unitNormal.y));
                maximumCeilingErrorMeters = std::max(
                    maximumCeilingErrorMeters, std::abs(static_cast<double>(vertex.positionChartMeters.y) - 124.0));
            }
        }
        for (std::size_t index = 0U; index + 2U < mesh.triangleIndices.size(); index += 3U) {
            const glm::vec3 first = mesh.vertices[mesh.triangleIndices[index]].positionChartMeters;
            const glm::vec3 second = mesh.vertices[mesh.triangleIndices[index + 1U]].positionChartMeters;
            const glm::vec3 third = mesh.vertices[mesh.triangleIndices[index + 2U]].positionChartMeters;
            if (glm::cross(second - first, third - first).y < -1.0e-5f) {
                ++overhangCeilingTriangleCount;
            }
        }
    }

    const auto bareHill = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                       .baseElevationMeters = 120.0,
                                                                       .eastSlopeGradient = 0.42,
                                                                       .coarseSiliciclasticMeters = 240.0f,
                                                                       .fineSiliciclasticMeters = 160.0f,
                                                                       .lithificationFraction = 0.90f,
                                                                   });
    const VolumetricTerrainColumnGrid hillGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *bareHill, testEarthRadiusMeters, 0, 0, 16U);
    double maximumSmoothHillResidualMeters = 0.0;
    for (const VolumetricTerrainBrickKey& key : planVolumetricTerrainBricksFromColumnGrid(hillGrid)) {
        const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(hillGrid, key);
        for (std::size_t vertexIndex = 0U; vertexIndex < mesh.surfaceVertexCount; ++vertexIndex) {
            const VolumetricTerrainVertex& vertex = mesh.vertices[vertexIndex];
            const VolumetricTerrainColumnContext column =
                interpolateVolumetricTerrainColumn(hillGrid, {static_cast<double>(vertex.positionChartMeters.x),
                                                              static_cast<double>(vertex.positionChartMeters.z)});
            maximumSmoothHillResidualMeters =
                std::max(maximumSmoothHillResidualMeters,
                         std::abs(static_cast<double>(vertex.positionChartMeters.y) - column.solidBedElevationMeters));
        }
    }

    // 2. Verify Band B <-> Band C 65,536 m gnomonic seam continuity even with a non-zero chart-offset ring anchor.
    constexpr double ringCenterEastMeters = 65'536.0;
    constexpr double ringCenterSouthMeters = -65'536.0;
    constexpr double innerHalfExtentMeters = 65'536.0;
    constexpr double outerHalfExtentMeters = 262'144.0;
    constexpr std::uint32_t subdivisions = 64U;
    constexpr std::uint32_t pyramidSide = 64U;
    const double cellSpacing = (2.0 * outerHalfExtentMeters) / static_cast<double>(pyramidSide);
    std::vector<double> pyramidBase(static_cast<std::size_t>(pyramidSide) * pyramidSide, 180.0);
    const HorizonEnvelopePyramidSpecification specification{
        .centerOriginEastMeters = ringCenterEastMeters,
        .centerOriginSouthMeters = ringCenterSouthMeters,
        .baseCellSpacingMeters = cellSpacing,
        .baseGridSideCells = pyramidSide,
        .planetRadiusMeters = testEarthRadiusMeters,
    };
    const HorizonEnvelopePyramid pyramid = buildHorizonEnvelopePyramid(specification, pyramidBase);
    std::vector<double> pinnedInnerElevations(4U * subdivisions, 180.0);
    const CurvedHorizonRingMesh ringMesh = buildCurvedHorizonRingMesh(
        pyramid, innerHalfExtentMeters, outerHalfExtentMeters, subdivisions, 8U, pinnedInnerElevations);

    double maximumOffOriginSeamGapMeters = 0.0;
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < 4U * subdivisions; ++perimeterIndex) {
        const glm::dvec2 pointPlanform = evaluateHorizonSquarePerimeterPoint(
            ringCenterEastMeters, ringCenterSouthMeters, innerHalfExtentMeters, perimeterIndex, subdivisions);
        const glm::dvec3 bandBProjected =
            projectChartPointGnomonicSphereMeters(pointPlanform.x, 180.0, pointPlanform.y, testEarthRadiusMeters);
        const glm::dvec3 bandCVertex = glm::dvec3(ringMesh.vertexPositionsMeters[perimeterIndex]);
        maximumOffOriginSeamGapMeters =
            std::max(maximumOffOriginSeamGapMeters, glm::length(bandBProjected - bandCVertex));
    }

    const bool bandAReachValid =
        volumetricMaximumBrickEdgeMeters == 256U &&
        volumetricTerrainCutoffRadiusMeters == threeBandTerrain::canonicalBandAMaximumDistanceMeters;
    const bool analyticalOverhangValid =
        overhangCeilingTriangleCount > 0U && minimumCeilingNormalY < -0.95 && maximumCeilingErrorMeters < 0.15;
    const bool smoothHillClean = maximumSmoothHillResidualMeters < 0.05;
    const bool offOriginSeamWatertight = maximumOffOriginSeamGapMeters < 0.05;
    const bool passed = bandAReachValid && analyticalOverhangValid && smoothHillClean && offOriginSeamWatertight;
    std::printf("[three-band-terrain] Phase B coupling | bandA3km=%d overhangTris=%u minCeilingNormalY=%.3f "
                "ceilingErr=%.4f m bareHillErr=%.2e m offOrigin65kmGap=%.4f m\n",
                bandAReachValid ? 1 : 0, overhangCeilingTriangleCount, minimumCeilingNormalY, maximumCeilingErrorMeters,
                maximumSmoothHillResidualMeters, maximumOffOriginSeamGapMeters);
    return passed;
}

} // namespace derivean::engine::test
