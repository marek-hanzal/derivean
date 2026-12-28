#include "planetary-autopsy/PlanetaryArtifactDetectors.hpp"

#include "breakline-meshlets/fn/CompileBreaklineMeshlet.hpp"
#include "horizon-envelope-pyramid/fn/BuildCurvedHorizonRingMesh.hpp"
#include "horizon-envelope-pyramid/fn/BuildHorizonEnvelopePyramid.hpp"
#include "horizon-envelope-pyramid/fn/EvaluateSphericalCurvature.hpp"
#include "horizon-envelope-pyramid/fn/QueryHorizonEnvelopePyramid.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::test::planetaryAutopsy::detail {
namespace {

[[nodiscard]] surfaceExplorer::SurfaceExplorer makePeakExplorer(const glm::dvec3& directionUnit) noexcept {
    surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = glm::normalize(directionUnit);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    return explorer;
}

[[nodiscard]] double sampleReliefElevationAtChart(const surfaceExplorer::SurfaceExplorer& explorer,
                                                  const surfaceExplorer::PlanetarySurfaceRelief& planetary,
                                                  double planetRadiusMeters, double eastMeters, double southMeters,
                                                  double filterWidthMeters, std::uint32_t& triangleHintInOut) noexcept {
    const glm::dvec3 localDirection = surfaceExplorer::surfaceChartUp({eastMeters, southMeters}, planetRadiusMeters);
    const glm::dvec3 direction = glm::normalize(explorer.east * localDirection.x + explorer.up * localDirection.y +
                                                explorer.south * localDirection.z);
    double elevationMeters = 0.0;
    static_cast<void>(surfaceExplorer::samplePlanetarySurfaceWithHint(
        planetary, direction, triangleHintInOut, &elevationMeters, nullptr, nullptr, true, nullptr, filterWidthMeters));
    return elevationMeters;
}

} // namespace

void populateBandABAndBandBCSeamMetrics(const simulation::planetColumns::PlanetColumns& columns,
                                        const surfaceExplorer::SurfaceRelief& surfaceRelief,
                                        double referenceSeaLevelMeters, core::WorkQueue* workQueue,
                                        ThreeBandTerrainAuditMetrics& metricsInOut) {
    const auto& grid = *columns.grid;
    const auto& planetary = *surfaceRelief.planetaryCells;
    const double planetRadiusMeters = std::max(planetary.referenceRadiusMeters, grid.planetRadiusMeters);
    const surfaceExplorer::SurfaceExplorer peakExplorer = makePeakExplorer(metricsInOut.mountainPeakDirectionUnit);

    // 1. Watertight 3,072 m Band A <-> Band B seam check on the real evolved mountain-peak site.
    const auto outerBandAGrid = surfaceVolumetricTerrain::sampleVolumetricTerrainColumnGrid(
        peakExplorer, planetary, planetRadiusMeters, 2'816, 0, 256U, &surfaceRelief);
    std::vector<double> bandABoundaryElevations(17U, 0.0);
    for (std::uint32_t southIndex = 0U; southIndex < 17U; ++southIndex) {
        const double southMeters = static_cast<double>(southIndex) * 16.0;
        bandABoundaryElevations[southIndex] =
            surfaceVolumetricTerrain::interpolateVolumetricTerrainColumn(outerBandAGrid, {3'072.0, southMeters})
                .solidBedElevationMeters;
    }
    breaklineMeshlets::StratifiedReliefTileInput bandBInnerTile{
        .gridPointCountEast = 17U,
        .gridPointCountSouth = 17U,
        .originEastMeters = 3'072.0,
        .originSouthMeters = 0.0,
        .nodeSpacingMeters = 16.0,
        .surfaceElevationMeters = std::vector<double>(17U * 17U, 0.0),
    };
    std::uint32_t hintTriangle = surfaceExplorer::invalidDelaunayTriangleHint;
    for (std::uint32_t southIndex = 0U; southIndex < 17U; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 17U; ++eastIndex) {
            bandBInnerTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 17U + eastIndex] =
                sampleReliefElevationAtChart(peakExplorer, planetary, planetRadiusMeters,
                                             3'072.0 + static_cast<double>(eastIndex) * 16.0,
                                             static_cast<double>(southIndex) * 16.0, 16.0, hintTriangle);
        }
    }
    breaklineMeshlets::BreaklineMeshletCompileOptions bandBInnerOptions{};
    bandBInnerOptions.boundaryStitch.westBorderElevationOverridesMeters = bandABoundaryElevations;
    const auto bandBInnerMeshlet = breaklineMeshlets::compileBreaklineAlignedMeshlet(bandBInnerTile, bandBInnerOptions);
    for (const auto& vertex : bandBInnerMeshlet.vertices) {
        if (std::abs(static_cast<double>(vertex.positionMeters.x) - 3'072.0) < 1.0e-3) {
            const auto southIndex =
                static_cast<std::size_t>(std::llround(static_cast<double>(vertex.positionMeters.z) / 16.0));
            if (southIndex < bandABoundaryElevations.size()) {
                metricsInOut.bandABThreeKilometerSeamMaximumGapMeters = std::max(
                    metricsInOut.bandABThreeKilometerSeamMaximumGapMeters,
                    std::abs(static_cast<double>(vertex.positionMeters.y) - bandABoundaryElevations[southIndex]));
            }
        }
    }

    // 2. Watertight 65,536 m Band B <-> Band C gnomonic seam check & 150+ km peak retention on the real evolved planet.
    constexpr double innerHalfExtentMeters = 65'536.0;
    constexpr double outerHalfExtentMeters = 262'144.0;
    constexpr std::uint32_t pyramidSide = 128U;
    constexpr std::uint32_t innerSubdivisions = 128U;
    const double cellSpacing = (2.0 * outerHalfExtentMeters) / static_cast<double>(pyramidSide);
    std::vector<double> pyramidBaseElevations(static_cast<std::size_t>(pyramidSide) * pyramidSide, 0.0);
    double trueDistantPeakElevation = -1.0e9;
    glm::dvec2 trueDistantPeakPoint{160'000.0, 0.0};
    simulation::planetColumns::dispatchDeterministicChunks(
        pyramidSide, 8U, workQueue, [&](std::size_t, std::size_t beginRow, std::size_t endRow) noexcept {
            std::uint32_t localHintTriangle = surfaceExplorer::invalidDelaunayTriangleHint;
            for (std::size_t southIndex = beginRow; southIndex < endRow; ++southIndex) {
                const double southMeters =
                    -outerHalfExtentMeters + (static_cast<double>(southIndex) + 0.5) * cellSpacing;
                for (std::uint32_t eastIndex = 0U; eastIndex < pyramidSide; ++eastIndex) {
                    const double eastMeters =
                        -outerHalfExtentMeters + (static_cast<double>(eastIndex) + 0.5) * cellSpacing;
                    pyramidBaseElevations[southIndex * pyramidSide + eastIndex] =
                        sampleReliefElevationAtChart(peakExplorer, planetary, planetRadiusMeters, eastMeters,
                                                     southMeters, cellSpacing, localHintTriangle);
                }
            }
        });
    for (std::uint32_t southIndex = 0U; southIndex < pyramidSide; ++southIndex) {
        const double southMeters = -outerHalfExtentMeters + (static_cast<double>(southIndex) + 0.5) * cellSpacing;
        for (std::uint32_t eastIndex = 0U; eastIndex < pyramidSide; ++eastIndex) {
            const double eastMeters = -outerHalfExtentMeters + (static_cast<double>(eastIndex) + 0.5) * cellSpacing;
            const double elevation =
                pyramidBaseElevations[static_cast<std::size_t>(southIndex) * pyramidSide + eastIndex];
            const double radialMeters = std::hypot(eastMeters, southMeters);
            if (radialMeters >= 150'000.0 && radialMeters <= 220'000.0 && elevation > trueDistantPeakElevation) {
                trueDistantPeakElevation = elevation;
                trueDistantPeakPoint = {eastMeters, southMeters};
            }
        }
    }
    const horizonEnvelopePyramid::HorizonEnvelopePyramidSpecification pyramidSpecification{
        .centerOriginEastMeters = 0.0,
        .centerOriginSouthMeters = 0.0,
        .baseCellSpacingMeters = cellSpacing,
        .baseGridSideCells = pyramidSide,
        .planetRadiusMeters = planetRadiusMeters,
    };
    const auto horizonPyramid =
        horizonEnvelopePyramid::buildHorizonEnvelopePyramid(pyramidSpecification, pyramidBaseElevations, workQueue);
    const double retainedDistantPeakElevation = horizonEnvelopePyramid::sampleRidgePreservingElevationMeters(
        horizonPyramid, trueDistantPeakPoint.x, trueDistantPeakPoint.y, glm::length(trueDistantPeakPoint));
    const double trueRelativePeak = trueDistantPeakElevation - referenceSeaLevelMeters;
    const double retainedRelativePeak = retainedDistantPeakElevation - referenceSeaLevelMeters;
    metricsInOut.bandCHorizonPeakRetentionFraction =
        trueRelativePeak > 100.0 ? (retainedRelativePeak / trueRelativePeak) : 1.0;

    constexpr std::uint32_t perimeterCount = 4U * innerSubdivisions;
    std::vector<double> innerSeamElevations(perimeterCount, 0.0);
    for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
        const glm::dvec2 point = horizonEnvelopePyramid::evaluateHorizonSquarePerimeterPoint(
            0.0, 0.0, innerHalfExtentMeters, perimeterIndex, innerSubdivisions);
        innerSeamElevations[perimeterIndex] = sampleReliefElevationAtChart(peakExplorer, planetary, planetRadiusMeters,
                                                                           point.x, point.y, 1'024.0, hintTriangle);
    }
    const auto horizonRing = horizonEnvelopePyramid::buildCurvedHorizonRingMesh(
        horizonPyramid, innerHalfExtentMeters, outerHalfExtentMeters, innerSubdivisions, 16U, innerSeamElevations);

    breaklineMeshlets::StratifiedReliefTileInput bandBOuterTile{
        .gridPointCountEast = 17U,
        .gridPointCountSouth = 17U,
        .originEastMeters = 57'344.0,
        .originSouthMeters = -4'096.0,
        .nodeSpacingMeters = 512.0,
        .surfaceElevationMeters = std::vector<double>(17U * 17U, 0.0),
    };
    for (std::uint32_t southIndex = 0U; southIndex < 17U; ++southIndex) {
        for (std::uint32_t eastIndex = 0U; eastIndex < 17U; ++eastIndex) {
            bandBOuterTile.surfaceElevationMeters[static_cast<std::size_t>(southIndex) * 17U + eastIndex] =
                sampleReliefElevationAtChart(peakExplorer, planetary, planetRadiusMeters,
                                             57'344.0 + static_cast<double>(eastIndex) * 512.0,
                                             -4'096.0 + static_cast<double>(southIndex) * 512.0, 1'024.0, hintTriangle);
        }
    }
    breaklineMeshlets::BreaklineMeshletCompileOptions bandBOuterOptions{};
    bandBOuterOptions.boundaryStitch.eastBorderStepCells = 2U;
    const auto bandBOuterMeshlet = breaklineMeshlets::compileBreaklineAlignedMeshlet(bandBOuterTile, bandBOuterOptions);
    for (const auto& vertex : bandBOuterMeshlet.vertices) {
        if (std::abs(static_cast<double>(vertex.positionMeters.x) - innerHalfExtentMeters) > 1.0e-3) {
            continue;
        }
        const glm::dvec3 bandBProjected = horizonEnvelopePyramid::projectChartPointGnomonicSphereMeters(
            static_cast<double>(vertex.positionMeters.x), static_cast<double>(vertex.positionMeters.y),
            static_cast<double>(vertex.positionMeters.z), planetRadiusMeters);
        double nearestGapMeters = std::numeric_limits<double>::infinity();
        for (std::uint32_t perimeterIndex = 0U; perimeterIndex < perimeterCount; ++perimeterIndex) {
            nearestGapMeters =
                std::min(nearestGapMeters,
                         glm::length(bandBProjected - glm::dvec3(horizonRing.vertexPositionsMeters[perimeterIndex])));
        }
        metricsInOut.bandBCSixtyFiveKilometerSeamMaximumGapMeters =
            std::max(metricsInOut.bandBCSixtyFiveKilometerSeamMaximumGapMeters, nearestGapMeters);
    }
}

} // namespace derivean::engine::test::planetaryAutopsy::detail
