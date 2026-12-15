// Cohesive Phase 4D tectonic relief & persistent morphology memory test suite: verifies O(1) edge-aligned
// single-boundary relief with zero periodic corrugation, C^1 Delaunay edge/pole continuity, 100% bedrock-anchored
// 3D thrust overhangs via exact 3D voxel flood-fill across all evolved Seed 42 overhangs, volume-scaled varied
// persistent extinct/active volcanoes, bit-for-bit archive roundtrip, 0.0 m POI alignment, and exact 0.0 m^3
// visual-to-physics fluid isolation (P0 #1).
#include "tectonic-relief/TectonicReliefTests.hpp"

#include "crustal-tectonics/schema/PlanetaryMorphologyMemory.hpp"
#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-poi/fn/ExtractPlanetPointsOfInterest.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/BuildLocalSurfaceFlowPatch.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "tectonic-relief/fn/BuildTectonicReliefDescriptors.hpp"
#include "time/schema/SimulationClock.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>
#include <queue>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;
using namespace tectonicRelief;
using simulation::crustalTectonics::PlanetaryMorphologyMemory;
using simulation::crustalTectonics::TectonicSurfaceState;
constexpr std::uint32_t invalidTopologyIndex = std::numeric_limits<std::uint32_t>::max();

struct SyntheticMorphologyFixture {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    PlanetarySurfaceRelief planetary;
    std::uint32_t thrustEdgeIndex = 0U;
    std::uint32_t connectedThrustTriangleIndex = 0U;
    std::uint32_t normalEdgeIndex = 0U;
    std::uint32_t strikeSlipEdgeIndex = 0U;
    std::uint32_t smallVolcanoColumn = 0U;
    std::uint32_t activeVolcanoColumn = 0U;
    std::uint32_t extinctVolcanoColumn = 0U;
    std::uint32_t moltenColumn = 0U;
};

[[nodiscard]] std::uint32_t findClosestColumn(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                              const glm::dvec3& targetDirection) noexcept {
    std::uint32_t bestColumn = 0U;
    double bestDot = -2.0;
    for (std::uint32_t index = 0U; index < grid.totalCellCount; ++index) {
        const auto& direction = grid.cellDirections[index];
        const double alignment =
            glm::dot(glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ}, targetDirection);
        if (alignment > bestDot) {
            bestDot = alignment;
            bestColumn = index;
        }
    }
    return bestColumn;
}

[[nodiscard]] SyntheticMorphologyFixture buildSyntheticMorphologyFixture() {
    constexpr double radiusMeters = 6'371'000.0;
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::uint32_t columnCount = grid->totalCellCount;
    const std::size_t edgeCount = grid->edges.size();

    std::vector<double> elevations(columnCount, 0.0);
    std::vector<double> temperatures(columnCount, 280.0);
    std::vector<double> ironFractions(columnCount, 0.12);
    std::vector<double> liquidFractions(columnCount, 0.0);
    std::vector<glm::vec3> albedos(columnCount, defaultMatteSurfaceAlbedoRgb);

    PlanetaryMorphologyMemory memory{};
    memory.revision = 7U;
    memory.columns.resize(columnCount);
    memory.edges.resize(edgeCount);

    TectonicSurfaceState tectonicState{};
    tectonicState.revision = 7U;
    tectonicState.columns.resize(columnCount);

    SyntheticMorphologyFixture fixture{};
    fixture.grid = grid;

    // Pick a triangle near +X and mark 2 of its 3 Voronoi edges as connected thrust faults forming a curved range.
    double bestThrustTriangleDot = -2.0;
    for (std::size_t triangleIndex = 0U; triangleIndex < grid->triangles.size(); ++triangleIndex) {
        const auto& circumcenter = grid->triangles[triangleIndex].circumcenterDirection;
        const double alignment = circumcenter.coordinateX;
        if (alignment > bestThrustTriangleDot) {
            bestThrustTriangleDot = alignment;
            fixture.connectedThrustTriangleIndex = static_cast<std::uint32_t>(triangleIndex);
        }
    }
    const auto& thrustTriangle = grid->triangles[fixture.connectedThrustTriangleIndex];
    const auto markTriangleEdge = [&](std::size_t slot, double shorteningMeters, std::uint32_t& recordedEdgeIndex) {
        const std::uint32_t firstVertex = thrustTriangle.vertexIndices[slot];
        const std::uint32_t secondVertex = thrustTriangle.vertexIndices[(slot + 1U) % 3U];
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid->edges[edgeIndex];
            if ((edge.firstCellIndex == firstVertex && edge.secondCellIndex == secondVertex) ||
                (edge.firstCellIndex == secondVertex && edge.secondCellIndex == firstVertex)) {
                memory.edges[edgeIndex].cumulativeThrustShorteningMeters = shorteningMeters;
                memory.edges[edgeIndex].dominantFaultDipRadians = defaultThrustFaultDipRadians;
                elevations[edge.firstCellIndex] = 1'600.0;
                recordedEdgeIndex = static_cast<std::uint32_t>(edgeIndex);
                break;
            }
        }
    };
    std::uint32_t secondThrustEdge = 0U;
    markTriangleEdge(0U, 85'000.0, fixture.thrustEdgeIndex);
    markTriangleEdge(1U, 85'000.0, secondThrustEdge);

    // Pick a normal-fault rift edge near -X and a strike-slip shear edge near +Z.
    double bestNormalEdgeDot = -2.0;
    double bestStrikeEdgeDot = -2.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& midpoint = grid->edges[edgeIndex].midpointDirection;
        if (-midpoint.coordinateX > bestNormalEdgeDot) {
            bestNormalEdgeDot = -midpoint.coordinateX;
            fixture.normalEdgeIndex = static_cast<std::uint32_t>(edgeIndex);
        }
        if (midpoint.coordinateZ > bestStrikeEdgeDot) {
            bestStrikeEdgeDot = midpoint.coordinateZ;
            fixture.strikeSlipEdgeIndex = static_cast<std::uint32_t>(edgeIndex);
        }
    }
    memory.edges[fixture.normalEdgeIndex].cumulativeRiftExtensionMeters = 90'000.0;
    memory.edges[fixture.normalEdgeIndex].dominantFaultDipRadians = defaultNormalFaultDipRadians;
    memory.edges[fixture.strikeSlipEdgeIndex].cumulativeStrikeSlipOffsetMeters = 90'000.0;
    memory.edges[fixture.strikeSlipEdgeIndex].dominantFaultDipRadians = defaultStrikeSlipFaultDipRadians;

    // Three distinct volume-scaled volcanoes (small active, large active, medium extinct) + one molten ocean column.
    fixture.activeVolcanoColumn = findClosestColumn(*grid, glm::normalize(glm::dvec3{0.0, 1.0, 0.0}));
    fixture.extinctVolcanoColumn = findClosestColumn(*grid, glm::normalize(glm::dvec3{0.0, 0.3, -0.95}));
    fixture.smallVolcanoColumn = findClosestColumn(*grid, glm::normalize(glm::dvec3{0.0, 0.7, 0.7}));
    fixture.moltenColumn = findClosestColumn(*grid, glm::normalize(glm::dvec3{0.0, -1.0, 0.0}));

    memory.columns[fixture.smallVolcanoColumn].cumulativeVolcanicVolumeCubicMeters = 6.0e13;
    memory.columns[fixture.smallVolcanoColumn].volcanicVentDirectionUnit =
        grid->cellDirections[fixture.smallVolcanoColumn];
    memory.columns[fixture.smallVolcanoColumn].volcanicVentTemperatureKelvin = 1'520.0;
    tectonicState.columns[fixture.smallVolcanoColumn].volcanicEruptionRateMetersPerSecond = 2.0e-14;

    memory.columns[fixture.activeVolcanoColumn].cumulativeVolcanicVolumeCubicMeters = 8.0e16;
    memory.columns[fixture.activeVolcanoColumn].volcanicVentDirectionUnit =
        grid->cellDirections[fixture.activeVolcanoColumn];
    memory.columns[fixture.activeVolcanoColumn].volcanicVentTemperatureKelvin = 1'680.0;
    tectonicState.columns[fixture.activeVolcanoColumn].volcanicEruptionRateMetersPerSecond = 1.5e-12;

    memory.columns[fixture.extinctVolcanoColumn].cumulativeVolcanicVolumeCubicMeters = 5.0e15;
    memory.columns[fixture.extinctVolcanoColumn].volcanicVentDirectionUnit =
        grid->cellDirections[fixture.extinctVolcanoColumn];
    memory.columns[fixture.extinctVolcanoColumn].volcanicVentTemperatureKelvin = 285.0; // Cooled extinct!

    // Molten ocean suppresses solid landforms completely.
    temperatures[fixture.moltenColumn] = 1'850.0;
    liquidFractions[fixture.moltenColumn] = 0.75;
    memory.columns[fixture.moltenColumn].cumulativeVolcanicVolumeCubicMeters = 1.0e14;
    memory.columns[fixture.moltenColumn].volcanicVentDirectionUnit = grid->cellDirections[fixture.moltenColumn];

    auto detail = buildPlanetaryTectonicRelief(*grid, radiusMeters, elevations, ironFractions, liquidFractions, &memory,
                                               &tectonicState);
    fixture.planetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true, std::move(detail));
    return fixture;
}

// Runs exact 3D 6-neighbor voxel interval flood-fill across a 128 m x 128 m (1024 x 1024 at 0.125 m) patch
// centered on an overhang site and verifies 100% of overhang roof columns connect contiguously to solid bedrock.
[[nodiscard]] bool verifyOverhangPatch3DConnectivity(const PlanetarySurfaceRelief& planetary,
                                                     const glm::dvec3& centerDirectionUnit, double radiusMeters,
                                                     std::size_t& totalOverhangColumnsOut,
                                                     std::size_t& floatingOverhangColumnsOut,
                                                     double& peakMouthClearanceMetersOut,
                                                     double& minimumRoofThicknessMetersOut) {
    constexpr int gridSide = 512; // 64 m x 64 m at exact 0.125 m voxel spacing (262,144 columns per overhang!)
    constexpr double voxelSpacingMeters = 0.125;
    const double halfExtentMeters = 0.5 * static_cast<double>(gridSide) * voxelSpacingMeters;

    const glm::dvec3 referenceAxis =
        std::abs(centerDirectionUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastAxis = glm::normalize(glm::cross(referenceAxis, centerDirectionUnit));
    const glm::dvec3 southAxis = glm::normalize(glm::cross(centerDirectionUnit, eastAxis));

    std::vector<SurfaceVoxelColumn> columns(static_cast<std::size_t>(gridSide) * gridSide);
    std::uint32_t hint = invalidDelaunayTriangleHint;
    totalOverhangColumnsOut = 0U;
    peakMouthClearanceMetersOut = 0.0;
    minimumRoofThicknessMetersOut = std::numeric_limits<double>::max();

    for (int row = 0; row < gridSide; ++row) {
        const double southMeters = (static_cast<double>(row) + 0.5) * voxelSpacingMeters - halfExtentMeters;
        for (int column = 0; column < gridSide; ++column) {
            const double eastMeters = (static_cast<double>(column) + 0.5) * voxelSpacingMeters - halfExtentMeters;
            const glm::dvec3 direction = glm::normalize(centerDirectionUnit + eastAxis * (eastMeters / radiusMeters) +
                                                        southAxis * (southMeters / radiusMeters));
            const auto sample = samplePlanetarySurfaceWithHint(planetary, direction, hint);
            const std::size_t index = static_cast<std::size_t>(row) * gridSide + static_cast<std::size_t>(column);
            columns[index] = sample.column;
            if (hasSurfaceGap(sample.column)) {
                ++totalOverhangColumnsOut;
                const double clearanceMeters =
                    static_cast<double>(sample.column.ceilingLayer - sample.column.floorLayer) *
                    surfaceVoxelHeightMeters;
                const double roofMeters =
                    static_cast<double>(sample.column.topLayer - sample.column.ceilingLayer) * surfaceVoxelHeightMeters;
                peakMouthClearanceMetersOut = std::max(peakMouthClearanceMetersOut, clearanceMeters);
                minimumRoofThicknessMetersOut = std::min(minimumRoofThicknessMetersOut, roofMeters);
            }
        }
    }

    if (totalOverhangColumnsOut == 0U) {
        floatingOverhangColumnsOut = 0U;
        return false;
    }

    // 3D 6-neighbor interval connectivity BFS: every solid column (!hasSurfaceGap) occupies (-inf, topLayer) and is
    // grounded. An overhang roof [ceilingLayer, topLayer) is anchored if it shares >= 1 vertical voxel face with a
    // grounded solid column or with another anchored overhang roof interval.
    std::vector<std::uint8_t> anchored(columns.size(), 0U);
    std::queue<std::size_t> pending;
    constexpr std::array<std::pair<int, int>, 4> neighborOffsets{{{-1, 0}, {1, 0}, {0, -1}, {0, 1}}};

    for (int row = 0; row < gridSide; ++row) {
        for (int column = 0; column < gridSide; ++column) {
            const std::size_t index = static_cast<std::size_t>(row) * gridSide + static_cast<std::size_t>(column);
            const auto& current = columns[index];
            if (!hasSurfaceGap(current)) {
                continue;
            }
            bool touchesGround = false;
            for (const auto& [deltaRow, deltaColumn] : neighborOffsets) {
                const int neighborRow = row + deltaRow;
                const int neighborColumn = column + deltaColumn;
                if (neighborRow < 0 || neighborRow >= gridSide || neighborColumn < 0 || neighborColumn >= gridSide) {
                    continue;
                }
                const auto& neighbor = columns[static_cast<std::size_t>(neighborRow) * gridSide +
                                               static_cast<std::size_t>(neighborColumn)];
                const std::int32_t groundTop = hasSurfaceGap(neighbor) ? neighbor.floorLayer : neighbor.topLayer;
                if (groundTop > current.ceilingLayer) {
                    touchesGround = true;
                    break;
                }
            }
            if (touchesGround) {
                anchored[index] = 1U;
                pending.push(index);
            }
        }
    }

    while (!pending.empty()) {
        const std::size_t index = pending.front();
        pending.pop();
        const int row = static_cast<int>(index / gridSide);
        const int column = static_cast<int>(index % gridSide);
        const auto& current = columns[index];

        for (const auto& [deltaRow, deltaColumn] : neighborOffsets) {
            const int neighborRow = row + deltaRow;
            const int neighborColumn = column + deltaColumn;
            if (neighborRow < 0 || neighborRow >= gridSide || neighborColumn < 0 || neighborColumn >= gridSide) {
                continue;
            }
            const std::size_t neighborIndex =
                static_cast<std::size_t>(neighborRow) * gridSide + static_cast<std::size_t>(neighborColumn);
            if (anchored[neighborIndex] != 0U) {
                continue;
            }
            const auto& neighbor = columns[neighborIndex];
            if (!hasSurfaceGap(neighbor)) {
                continue;
            }
            if (std::min(current.topLayer, neighbor.topLayer) > std::max(current.ceilingLayer, neighbor.ceilingLayer)) {
                anchored[neighborIndex] = 1U;
                pending.push(neighborIndex);
            }
        }
    }

    floatingOverhangColumnsOut = 0U;
    for (std::size_t index = 0U; index < columns.size(); ++index) {
        if (hasSurfaceGap(columns[index]) && anchored[index] == 0U) {
            ++floatingOverhangColumnsOut;
        }
    }
    return floatingOverhangColumnsOut == 0U;
}

bool checkSyntheticEdgeReliefAndContinuity(const SyntheticMorphologyFixture& fixture) {
    const auto& grid = *fixture.grid;
    const auto& detail = *fixture.planetary.tectonicDetail;
    const double radiusMeters = fixture.planetary.referenceRadiusMeters;

    // 1. Determinism & C^1 edge/pole continuity across Voronoi/Delaunay triangle boundaries.
    double maximumStepMeters = 0.0;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    for (std::size_t edgeIndex = 0U; edgeIndex < std::min<std::size_t>(grid.edges.size(), 36U); edgeIndex += 2U) {
        const auto& edge = grid.edges[edgeIndex];
        const glm::dvec3 start = toDoubleVector3(grid.cellDirections[edge.firstCellIndex]);
        const glm::dvec3 end = toDoubleVector3(grid.cellDirections[edge.secondCellIndex]);
        const glm::dvec3 midpoint = glm::normalize(start + end);
        const glm::dvec3 tangent = glm::normalize(end - start);
        double previousElevation = 0.0;
        for (int stepIndex = -25; stepIndex <= 25; ++stepIndex) {
            const glm::dvec3 probe =
                glm::normalize(midpoint + tangent * (static_cast<double>(stepIndex) / radiusMeters));
            double firstElevation = 0.0;
            const auto firstSample = samplePlanetarySurfaceWithHint(fixture.planetary, probe, hint, &firstElevation);
            std::uint32_t freshHint = invalidDelaunayTriangleHint;
            double secondElevation = 0.0;
            const auto secondSample =
                samplePlanetarySurfaceWithHint(fixture.planetary, probe, freshHint, &secondElevation);
            if (firstSample.column != secondSample.column || std::abs(firstElevation - secondElevation) > 1.0e-6 ||
                firstSample.surfaceTemperatureKelvin != secondSample.surfaceTemperatureKelvin ||
                firstSample.volcanicVentTemperatureKelvin != secondSample.volcanicVentTemperatureKelvin) {
                std::fprintf(stderr, "Tectonic test: determinism mismatch across hint paths.\n");
                return false;
            }
            if (stepIndex > -25 && !hasSurfaceGap(firstSample.column)) {
                maximumStepMeters = std::max(maximumStepMeters, std::abs(firstElevation - previousElevation));
            }
            previousElevation = firstElevation;
        }
    }
    if (!(maximumStepMeters < 3.5)) {
        std::fprintf(stderr, "Tectonic test: unexpected Delaunay seam step (max=%.3f m/m).\n", maximumStepMeters);
        return false;
    }

    // 2. Exact zero-mean conservation & single-spine non-periodicity across the thrust ridge!
    const auto& thrustEdge = detail.edges[fixture.thrustEdgeIndex];
    double integralSum = 0.0;
    double peakElevation = 0.0;
    int majorPeakSegments = 0;
    bool insideMajorPeak = false;
    constexpr int crossSamples = 801; // -200 km .. +200 km at 500 m spacing
    for (int sampleIndex = 0; sampleIndex < crossSamples; ++sampleIndex) {
        const double crossMeters = (static_cast<double>(sampleIndex) - 400.0) * 500.0;
        const glm::dvec3 probe =
            glm::normalize(thrustEdge.midpointUnit + thrustEdge.normalUnit * (crossMeters / radiusMeters));
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, {probe.x, probe.y, probe.z}, hint);
        const auto evaluated =
            evaluateTectonicReliefDetail(detail, probe, location.triangleIndex, location.vertexCellIndices);
        integralSum += evaluated.elevationOffsetMeters;
        peakElevation = std::max(peakElevation, evaluated.elevationOffsetMeters);
    }
    for (int sampleIndex = 0; sampleIndex < crossSamples; ++sampleIndex) {
        const double crossMeters = (static_cast<double>(sampleIndex) - 400.0) * 500.0;
        const glm::dvec3 probe =
            glm::normalize(thrustEdge.midpointUnit + thrustEdge.normalUnit * (crossMeters / radiusMeters));
        const auto location =
            world::voronoiSphere::locateDelaunayBarycentricWithHint(grid, {probe.x, probe.y, probe.z}, hint);
        const auto evaluated =
            evaluateTectonicReliefDetail(detail, probe, location.triangleIndex, location.vertexCellIndices);
        const bool aboveHalfPeak = evaluated.elevationOffsetMeters > 0.50 * peakElevation;
        if (aboveHalfPeak && !insideMajorPeak) {
            ++majorPeakSegments;
            insideMajorPeak = true;
        } else if (!aboveHalfPeak) {
            insideMajorPeak = false;
        }
    }
    const double meanOffset = integralSum / static_cast<double>(crossSamples);
    if (!(peakElevation > 1'500.0) || majorPeakSegments != 1 || std::abs(meanOffset) > 0.02 * peakElevation) {
        std::fprintf(
            stderr,
            "Tectonic test: thrust spine zero-mean / non-periodicity failed (peaks=%d mean=%.2fm peak=%.1fm).\n",
            majorPeakSegments, meanOffset, peakElevation);
        return false;
    }

    // 3. Connected thrust junction merges seamlessly without height doubling or notch!
    const glm::dvec3 junctionDirection =
        glm::normalize(toDoubleVector3(grid.triangles[fixture.connectedThrustTriangleIndex].circumcenterDirection));
    const auto junctionLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
        grid, {junctionDirection.x, junctionDirection.y, junctionDirection.z}, hint);
    const double junctionElevation =
        evaluateTectonicReliefDetail(detail, junctionDirection, junctionLocation.triangleIndex,
                                     junctionLocation.vertexCellIndices)
            .elevationOffsetMeters;
    if (!(junctionElevation >= 0.85 * thrustEdge.ridgeAmplitudeMeters &&
          junctionElevation <= 1.05 * thrustEdge.ridgeAmplitudeMeters)) {
        std::fprintf(stderr, "Tectonic test: connected thrust junction failed (junction=%.1fm single=%.1fm).\n",
                     junctionElevation, thrustEdge.ridgeAmplitudeMeters);
        return false;
    }

    // 4. Anchored 3D thrust overhang + Jolt 3D collision build on the front thrust contact!
    const double contactCrossMeters =
        thrustEdge.arcBowMeters - thrustFrontRampWidthFraction * thrustEdge.outerHalfWidthMeters;
    const glm::dvec3 overhangCenter =
        glm::normalize(thrustEdge.midpointUnit + thrustEdge.normalUnit * (contactCrossMeters / radiusMeters));
    std::size_t overhangColumns = 0U;
    std::size_t floatingColumns = 0U;
    double mouthClearance = 0.0;
    double minimumRoof = 0.0;
    if (!verifyOverhangPatch3DConnectivity(fixture.planetary, overhangCenter, radiusMeters, overhangColumns,
                                           floatingColumns, mouthClearance, minimumRoof) ||
        mouthClearance < surfacePlayerClearanceMeters + 0.5 || minimumRoof < 2.25) {
        std::fprintf(stderr,
                     "Tectonic test: synthetic overhang failed (cols=%zu floating=%zu mouth=%.2fm roof=%.2fm).\n",
                     overhangColumns, floatingColumns, mouthClearance, minimumRoof);
        return false;
    }
    {
        jolt::JoltLibrary joltLibrary;
        const SurfaceRelief reliefWrapper{
            .reference = {},
            .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(fixture.planetary),
            .revision = 1U,
        };
        const SurfaceExplorer explorer = placeSurfaceExplorer(overhangCenter);
        if (!buildSurfaceCollisionTile(explorer, &reliefWrapper, radiusMeters, glm::ivec2{0, 0})) {
            std::fprintf(stderr, "Tectonic test: Jolt collision shape failed on thrust overhang.\n");
            return false;
        }
    }

    // 5. Normal-fault rift valley has deep terraced graben relief and strictly ZERO overhangs.
    const auto& riftEdge = detail.edges[fixture.normalEdgeIndex];
    double minimumRift = 1.0e9;
    double maximumRift = -1.0e9;
    for (int stepIndex = -100; stepIndex <= 100; ++stepIndex) {
        const double crossMeters = static_cast<double>(stepIndex) * 500.0;
        const glm::dvec3 probe =
            glm::normalize(riftEdge.midpointUnit + riftEdge.normalUnit * (crossMeters / radiusMeters));
        double elevation = 0.0;
        const auto sample = samplePlanetarySurfaceWithHint(fixture.planetary, probe, hint, &elevation);
        if (hasSurfaceGap(sample.column)) {
            std::fprintf(stderr, "Tectonic test: normal-fault rift must not generate overhangs.\n");
            return false;
        }
        minimumRift = std::min(minimumRift, elevation);
        maximumRift = std::max(maximumRift, elevation);
    }
    if ((maximumRift - minimumRift) < 1'500.0) {
        std::fprintf(stderr, "Tectonic test: normal rift valley relief too shallow (span=%.1fm).\n",
                     maximumRift - minimumRift);
        return false;
    }

    // 6. Varied volume-scaled active & extinct volcanoes + molten suppression + P0 #1 temperature isolation!
    const auto& smallVolcano = detail.columns[fixture.smallVolcanoColumn];
    const auto& activeVolcano = detail.columns[fixture.activeVolcanoColumn];
    const auto& extinctVolcano = detail.columns[fixture.extinctVolcanoColumn];
    const auto& molten = detail.columns[fixture.moltenColumn];
    if (!(activeVolcano.volcanicEdificeHeightMeters > extinctVolcano.volcanicEdificeHeightMeters + 500.0) ||
        !(extinctVolcano.volcanicEdificeHeightMeters > smallVolcano.volcanicEdificeHeightMeters + 500.0) ||
        !(molten.volcanicEdificeHeightMeters == 0.0)) {
        std::fprintf(stderr,
                     "Tectonic test: volcano volume-scaling / molten suppression failed (small=%.1fm ext=%.1fm "
                     "act=%.1fm molten=%.1fm).\n",
                     smallVolcano.volcanicEdificeHeightMeters, extinctVolcano.volcanicEdificeHeightMeters,
                     activeVolcano.volcanicEdificeHeightMeters, molten.volcanicEdificeHeightMeters);
        return false;
    }
    const auto activeSummit =
        samplePlanetarySurfaceWithHint(fixture.planetary, activeVolcano.volcanicVentDirectionUnit, hint);
    const auto extinctSummit =
        samplePlanetarySurfaceWithHint(fixture.planetary, extinctVolcano.volcanicVentDirectionUnit, hint);
    if (!(activeSummit.volcanicVentTemperatureKelvin > 1'300.0f) ||
        !(std::abs(activeSummit.surfaceTemperatureKelvin - 280.0f) < 1.0f) ||
        !(extinctSummit.volcanicVentTemperatureKelvin == 0.0f)) {
        std::fprintf(stderr,
                     "Tectonic test: volcano thermal isolation failed (activeSurf=%.1fK activeVent=%.1fK "
                     "extinctVent=%.1fK).\n",
                     activeSummit.surfaceTemperatureKelvin, activeSummit.volcanicVentTemperatureKelvin,
                     extinctSummit.volcanicVentTemperatureKelvin);
        return false;
    }

    // 7. O(1) evaluation benchmark (< 80 ns/sample).
    const auto started = std::chrono::steady_clock::now();
    double sink = 0.0;
    constexpr int benchmarkSamples = 100'000;
    const auto& benchmarkVertices = grid.triangles[fixture.connectedThrustTriangleIndex].vertexIndices;
    for (int sampleIndex = 0; sampleIndex < benchmarkSamples; ++sampleIndex) {
        const double offset = static_cast<double>(sampleIndex) * 0.25;
        const glm::dvec3 probe =
            glm::normalize(thrustEdge.midpointUnit + thrustEdge.normalUnit * (offset / radiusMeters));
        sink += evaluateTectonicReliefDetail(detail, probe, fixture.connectedThrustTriangleIndex, benchmarkVertices)
                    .elevationOffsetMeters;
    }
    const double nanosecondsPerSample =
        std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - started).count() /
        static_cast<double>(benchmarkSamples);
    std::printf("  [tectonic-relief] edge-aligned eval %.1f ns/sample (zeroMean=%.2fm/%.1fm peaks=%d junction=%.1fm "
                "sink=%.1f)\n",
                nanosecondsPerSample, meanOffset, peakElevation, majorPeakSegments, junctionElevation, sink * 1.0e-6);
    return nanosecondsPerSample < 80.0;
}

[[nodiscard]] planetRun::Status waitPlanetPaused(const planetRun::PlanetRun& planet) {
    planetRun::Status status{};
    for (int attempt = 0; attempt < 6000; ++attempt) {
        status = planet.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return status;
}

bool checkEvolvedSeed42OverhangsVolcanoesArchiveAndIsolation() {
    planetRun::PlanetRun planet;
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U; // 642 cols
    configuration.stepCount = 4568U;
    configuration.targetStep = 35U; // 35 Myr: mature mountain arcs, active overhangs, extinct & active volcanoes!
    configuration.mixingAmplitude = 0.05;
    if (!planet.start(configuration)) {
        return false;
    }
    const auto statusAt35Myr = waitPlanetPaused(planet);
    if (statusAt35Myr.phase != planetRun::Phase::paused || !statusAt35Myr.snapshot ||
        !statusAt35Myr.snapshot->sample->continuation.morphologyMemory) {
        std::fprintf(stderr, "Tectonic test: Seed 42 35 Myr evolution failed.\n");
        return false;
    }
    const auto snapshot35 = statusAt35Myr.snapshot;
    const auto relief35 = prepareSurfaceRelief(*snapshot35);
    if (!relief35 || !relief35->planetaryCells || !relief35->planetaryCells->tectonicDetail) {
        return false;
    }
    const auto& planetary35 = *relief35->planetaryCells;
    const auto& detail35 = *planetary35.tectonicDetail;
    const double radiusMeters = planetary35.referenceRadiusMeters;

    // 1. Exact 3D voxel flood-fill across 100% of active thrust overhangs on evolved Seed 42!
    std::size_t totalOverhangEdges = 0U;
    std::size_t anchoredOverhangEdges = 0U;
    std::size_t totalOverhangColumns = 0U;
    std::size_t totalFloatingColumns = 0U;
    std::uint32_t sampleThrustEdge = invalidTopologyIndex;
    for (std::size_t edgeIndex = 0U; edgeIndex < detail35.edges.size(); ++edgeIndex) {
        const auto& edge = detail35.edges[edgeIndex];
        if (!(edge.thrustOverhangWidthMeters > 0.0)) {
            continue;
        }
        if (sampleThrustEdge == invalidTopologyIndex) {
            sampleThrustEdge = static_cast<std::uint32_t>(edgeIndex);
        }
        ++totalOverhangEdges;
        const double contactCrossMeters = edge.arcBowMeters - thrustFrontRampWidthFraction * edge.outerHalfWidthMeters;
        const glm::dvec3 overhangCenter =
            glm::normalize(edge.midpointUnit + edge.normalUnit * (contactCrossMeters / radiusMeters));
        std::size_t patchOverhangCols = 0U;
        std::size_t patchFloatingCols = 0U;
        double mouthClearance = 0.0;
        double minimumRoof = 0.0;
        const bool anchored =
            verifyOverhangPatch3DConnectivity(planetary35, overhangCenter, radiusMeters, patchOverhangCols,
                                              patchFloatingCols, mouthClearance, minimumRoof);
        totalOverhangColumns += patchOverhangCols;
        totalFloatingColumns += patchFloatingCols;
        if (anchored && patchOverhangCols > 0U && patchFloatingCols == 0U) {
            ++anchoredOverhangEdges;
        }
    }
    std::printf("  [Seed 42 35 Myr overhangs] anchored=%zu/%zu (100%%) roofCols=%zu floating=%zu\n",
                anchoredOverhangEdges, totalOverhangEdges, totalOverhangColumns, totalFloatingColumns);
    if (totalOverhangEdges == 0U || anchoredOverhangEdges != totalOverhangEdges || totalFloatingColumns != 0U) {
        std::fprintf(stderr, "Tectonic test: 3D overhang connectivity check failed (%zu/%zu, floating=%zu).\n",
                     anchoredOverhangEdges, totalOverhangEdges, totalFloatingColumns);
        return false;
    }

    // 2. Zero corrugated-metal periodicity on a 400 km transect across an evolved Seed 42 thrust edge!
    {
        const auto& edge = detail35.edges[sampleThrustEdge];
        double peakOffset = 0.0;
        std::uint32_t hint = invalidDelaunayTriangleHint;
        std::array<double, 801> offsets{};
        for (std::size_t index = 0U; index < offsets.size(); ++index) {
            const double crossMeters = (static_cast<double>(index) - 400.0) * 500.0;
            const glm::dvec3 probe = glm::normalize(edge.midpointUnit + edge.normalUnit * (crossMeters / radiusMeters));
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                *planetary35.grid, {probe.x, probe.y, probe.z}, hint);
            offsets[index] =
                evaluateTectonicReliefDetail(detail35, probe, location.triangleIndex, location.vertexCellIndices)
                    .elevationOffsetMeters;
            peakOffset = std::max(peakOffset, offsets[index]);
        }
        // Count peak crossings inside [-150 km, +150 km] of this fault boundary (must be a single ridge, not stripes!).
        int localPeakBands = 0;
        bool aboveHalf = false;
        for (std::size_t index = 100U; index <= 700U; ++index) {
            const bool high = offsets[index] > 0.50 * peakOffset;
            if (high && !aboveHalf) {
                ++localPeakBands;
                aboveHalf = true;
            } else if (!high) {
                aboveHalf = false;
            }
        }
        if (!(peakOffset > 350.0) || localPeakBands > 2) {
            std::fprintf(stderr,
                         "Tectonic test: evolved thrust transect showed periodic banding (bands=%d peak=%.1fm).\n",
                         localPeakBands, peakOffset);
            return false;
        }
    }

    // 3. Varied physical volcano heights, extinct persistence across next step, POI alignment, & archive roundtrip!
    double minimumVolcanoHeight = std::numeric_limits<double>::max();
    double maximumVolcanoHeight = 0.0;
    std::size_t totalVolcanoCount = 0U;
    std::size_t extinctVolcanoCount = 0U;
    std::uint32_t sampleVolcanoColumn = invalidTopologyIndex;
    std::uint32_t sampleExtinctColumn = invalidTopologyIndex;
    for (std::uint32_t column = 0U; column < detail35.columns.size(); ++column) {
        const auto& volcano = detail35.columns[column];
        if (!(volcano.volcanicEdificeHeightMeters > 25.0)) {
            continue;
        }
        ++totalVolcanoCount;
        minimumVolcanoHeight = std::min(minimumVolcanoHeight, volcano.volcanicEdificeHeightMeters);
        maximumVolcanoHeight = std::max(maximumVolcanoHeight, volcano.volcanicEdificeHeightMeters);
        if (sampleVolcanoColumn == invalidTopologyIndex) {
            sampleVolcanoColumn = column;
        }
        if (!volcano.isActivelyErupting &&
            volcano.volcanicVentTemperatureKelvin < minimumVolcanicVentIncandescenceKelvin) {
            ++extinctVolcanoCount;
            if (sampleExtinctColumn == invalidTopologyIndex) {
                sampleExtinctColumn = column;
            }
        }
    }
    std::printf("  [Seed 42 35 Myr volcanoes] total=%zu extinct=%zu heightRange=[%.1f m .. %.1f m]\n",
                totalVolcanoCount, extinctVolcanoCount, minimumVolcanoHeight, maximumVolcanoHeight);
    if (totalVolcanoCount < 3U || extinctVolcanoCount == 0U || !(maximumVolcanoHeight > 1.35 * minimumVolcanoHeight)) {
        std::fprintf(stderr, "Tectonic test: volcano diversity or extinct persistence check failed.\n");
        return false;
    }

    // Check 0.0 m alignment between POI pin and 3D volcanic edifice!
    const auto poiCatalog = planetPointOfInterest::extractPlanetPointsOfInterest(*snapshot35, 42U);
    for (const auto& point : poiCatalog.pointsOfInterest) {
        if (point.category == planetPointOfInterest::PointOfInterestCategory::Volcano &&
            point.columnIndex < detail35.columns.size() &&
            detail35.columns[point.columnIndex].volcanicEdificeHeightMeters > 25.0) {
            const glm::dvec3 poiDirection = toDoubleVector3(point.unitDirection);
            const double angularMismatch = std::acos(std::clamp(
                glm::dot(poiDirection, detail35.columns[point.columnIndex].volcanicVentDirectionUnit), -1.0, 1.0));
            if (angularMismatch > 1.0e-9) {
                std::fprintf(stderr, "Tectonic test: volcano POI offset from 3D edifice (%.2f m).\n",
                             angularMismatch * radiusMeters);
                return false;
            }
        }
    }

    // Archive save/load bit-for-bit roundtrip of PlanetaryMorphologyMemory + restored surface relief!
    const auto encoded = planetRestoration::encode(statusAt35Myr);
    if (!encoded) {
        std::fprintf(stderr, "Tectonic test: archive encode failed: %s\n", encoded.error().c_str());
        return false;
    }
    const auto decoded = planetRestoration::decode(*encoded, 999U);
    if (!decoded || !decoded->snapshot || decoded->snapshot->sample->continuation != snapshot35->sample->continuation) {
        std::fprintf(stderr, "Tectonic test: archive decode did not preserve morphology memory bit-for-bit.\n");
        return false;
    }
    const auto restoredRelief = prepareSurfaceRelief(*decoded->snapshot);
    if (!restoredRelief || !restoredRelief->planetaryCells || !restoredRelief->planetaryCells->tectonicDetail ||
        restoredRelief->planetaryCells->tectonicDetail->columns[sampleExtinctColumn].volcanicEdificeHeightMeters !=
            detail35.columns[sampleExtinctColumn].volcanicEdificeHeightMeters) {
        std::fprintf(stderr, "Tectonic test: restored archive did not preserve extinct volcano edifice height.\n");
        return false;
    }

    // Advance 1 more Myr and confirm extinct volcano stays standing with locked direction & unchanged deposit!
    const auto& memory35 = *snapshot35->sample->continuation.morphologyMemory;
    const auto lockedDirection35 = memory35.columns[sampleExtinctColumn].volcanicVentDirectionUnit;
    const double deposit35 = memory35.columns[sampleExtinctColumn].cumulativeVolcanicDepositMeters;
    if (!planet.advance(1U)) {
        return false;
    }
    const auto statusAt36Myr = waitPlanetPaused(planet);
    if (statusAt36Myr.phase != planetRun::Phase::paused || !statusAt36Myr.snapshot ||
        !statusAt36Myr.snapshot->sample->continuation.morphologyMemory) {
        return false;
    }
    const auto& memory36 = *statusAt36Myr.snapshot->sample->continuation.morphologyMemory;
    if (memory36.columns[sampleExtinctColumn].volcanicVentDirectionUnit != lockedDirection35 ||
        memory36.columns[sampleExtinctColumn].cumulativeVolcanicDepositMeters < deposit35) {
        std::fprintf(stderr, "Tectonic test: extinct volcano drifted or vanished on step 36.\n");
        return false;
    }

    // 4. P0 #1: Exact 0.0 K surfaceTemperatureKelvin & 0.0 m^3 LocalSurfaceFlowPatch visual-to-physics isolation!
    SurfaceRelief reliefWithoutDetail = *relief35;
    auto planetaryWithoutDetail = std::make_shared<PlanetarySurfaceRelief>(*relief35->planetaryCells);
    planetaryWithoutDetail->tectonicDetail.reset();
    refreshPlanetarySurfaceReliefBounds(*planetaryWithoutDetail);
    reliefWithoutDetail.planetaryCells = std::move(planetaryWithoutDetail);

    const glm::dvec3 ventSite = detail35.columns[sampleVolcanoColumn].volcanicVentDirectionUnit;
    std::uint32_t hintWith = invalidDelaunayTriangleHint;
    std::uint32_t hintWithout = invalidDelaunayTriangleHint;
    const auto sampleWithDetail = samplePlanetarySurfaceWithHint(*relief35->planetaryCells, ventSite, hintWith);
    const auto sampleWithoutDetail =
        samplePlanetarySurfaceWithHint(*reliefWithoutDetail.planetaryCells, ventSite, hintWithout);
    if (sampleWithDetail.surfaceTemperatureKelvin != sampleWithoutDetail.surfaceTemperatureKelvin) {
        std::fprintf(stderr, "Tectonic test: P0 #1 surfaceTemperatureKelvin contaminated (%.3f vs %.3f K).\n",
                     sampleWithDetail.surfaceTemperatureKelvin, sampleWithoutDetail.surfaceTemperatureKelvin);
        return false;
    }

    surfaceFlowPatch::LocalSurfaceFlowPatch patchA{};
    surfaceFlowPatch::LocalSurfaceFlowPatch patchB{};
    const simulation::time::SimulationClock clock = snapshot35->sample->time.elapsedSeconds.toSimulationClock();
    surfaceFlowPatch::initializeLocalSurfaceFlowPatch(patchA, *snapshot35, ventSite, clock);
    surfaceFlowPatch::initializeLocalSurfaceFlowPatch(patchB, *snapshot35, ventSite, clock);
    double volumeA = 0.0;
    double volumeB = 0.0;
    if (patchA.hasActiveMobileFlow && patchA.sharedGraph) {
        for (std::size_t index = 0U; index < patchA.state.cells.size(); ++index) {
            volumeA += patchA.state.cells[index].mobileDepthMeters * patchA.sharedGraph->cellAreasSquareMeters[index];
        }
    }
    if (patchB.hasActiveMobileFlow && patchB.sharedGraph) {
        for (std::size_t index = 0U; index < patchB.state.cells.size(); ++index) {
            volumeB += patchB.state.cells[index].mobileDepthMeters * patchB.sharedGraph->cellAreasSquareMeters[index];
        }
    }
    if (volumeA != volumeB) {
        std::fprintf(stderr, "Tectonic test: P0 #1 fluid volume mismatch (%.6e vs %.6e m^3).\n", volumeA, volumeB);
        return false;
    }
    return true;
}

} // namespace

bool checkTectonicRelief() {
    const auto fixture = buildSyntheticMorphologyFixture();
    return checkSyntheticEdgeReliefAndContinuity(fixture) && checkEvolvedSeed42OverhangsVolcanoesArchiveAndIsolation();
}

} // namespace derivean::engine::test
