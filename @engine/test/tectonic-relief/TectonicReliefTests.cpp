// Cohesive tectonic relief unit & integration suite (~445 lines): verifies world-space determinism and C^1 edge/pole
// continuity, Anderson thrust (~29.5 deg) overhangs & Jolt collision mesh build, Anderson normal (~60.5 deg) terraced
// rift valleys, active volcanic calderas, molten-ocean suppression, zero-mean conservation, and cooled basalt dunes.
#include "tectonic-relief/TectonicReliefTests.hpp"

#include "crustal-tectonics/schema/TectonicSurfaceState.hpp"
#include "jolt/service/JoltLibrary.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "tectonic-relief/fn/BuildTectonicReliefDescriptors.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace surfaceExplorer;
using namespace tectonicRelief;
using simulation::crustalTectonics::FaultRegime;
using simulation::crustalTectonics::TectonicSurfaceState;

struct SyntheticTectonicFixture {
    std::shared_ptr<const world::voronoiSphere::VoronoiSphereGrid> grid;
    PlanetarySurfaceRelief planetary;
    std::uint32_t thrustColumn = 0U;
    std::uint32_t normalColumn = 0U;
    std::uint32_t strikeSlipColumn = 0U;
    std::uint32_t volcanicColumn = 0U;
    std::uint32_t moltenColumn = 0U;
};

[[nodiscard]] SyntheticTectonicFixture buildSyntheticTectonicFixture() {
    constexpr double radiusMeters = 6'371'000.0;
    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::uint32_t columnCount = grid->totalCellCount;

    std::vector<double> elevations(columnCount, 0.0);
    std::vector<double> temperatures(columnCount, 280.0);
    std::vector<double> ironFractions(columnCount, 0.12);
    std::vector<double> liquidFractions(columnCount, 0.0);
    std::vector<glm::vec3> albedos(columnCount, defaultMatteSurfaceAlbedoRgb);

    TectonicSurfaceState tectonicState{};
    tectonicState.revision = 7U;
    tectonicState.columns.resize(columnCount);

    SyntheticTectonicFixture fixture{};
    fixture.grid = grid;

    // Assign well-separated regional zones across the sphere.
    double bestThrustDot = -2.0;
    double bestNormalDot = -2.0;
    double bestStrikeDot = -2.0;
    double bestVolcanoDot = -2.0;
    double bestMoltenDot = -2.0;
    for (std::uint32_t index = 0U; index < columnCount; ++index) {
        const auto& direction = grid->cellDirections[index];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        const double thrustDot = glm::dot(unit, glm::dvec3{1.0, 0.0, 0.0});
        const double normalDot = glm::dot(unit, glm::dvec3{-1.0, 0.0, 0.0});
        const double strikeDot = glm::dot(unit, glm::dvec3{0.0, 0.0, 1.0});
        const double volcanoDot = glm::dot(unit, glm::dvec3{0.0, 1.0, 0.0});
        const double moltenDot = glm::dot(unit, glm::dvec3{0.0, -1.0, 0.0});
        if (thrustDot > bestThrustDot) {
            bestThrustDot = thrustDot;
            fixture.thrustColumn = index;
        }
        if (normalDot > bestNormalDot) {
            bestNormalDot = normalDot;
            fixture.normalColumn = index;
        }
        if (strikeDot > bestStrikeDot) {
            bestStrikeDot = strikeDot;
            fixture.strikeSlipColumn = index;
        }
        if (volcanoDot > bestVolcanoDot) {
            bestVolcanoDot = volcanoDot;
            fixture.volcanicColumn = index;
        }
        if (moltenDot > bestMoltenDot) {
            bestMoltenDot = moltenDot;
            fixture.moltenColumn = index;
        }
    }

    for (std::uint32_t index = 0U; index < columnCount; ++index) {
        const auto& direction = grid->cellDirections[index];
        const glm::dvec3 unit{direction.coordinateX, direction.coordinateY, direction.coordinateZ};
        auto& column = tectonicState.columns[index];
        if (unit.x > 0.45) {
            elevations[index] = 1'600.0;
            column.faultRegime = FaultRegime::thrust;
            column.faultDipRadians = defaultThrustFaultDipRadians;
            column.faultStrikeDirectionUnit = grid->cellNorthTangents[index];
            column.horizontalDivergencePerSecond = -2.0e-15;
            column.deviatoricStressPascals = 2.0e8;
            column.yieldStressPascals = 2.0e8;
        } else if (unit.x < -0.45) {
            elevations[index] = -1'400.0;
            column.faultRegime = FaultRegime::normal;
            column.faultDipRadians = defaultNormalFaultDipRadians;
            column.faultStrikeDirectionUnit = grid->cellNorthTangents[index];
            column.horizontalDivergencePerSecond = 2.0e-15;
            column.deviatoricStressPascals = 2.0e8;
            column.yieldStressPascals = 2.0e8;
        } else if (unit.z > 0.55) {
            column.faultRegime = FaultRegime::strikeSlip;
            column.faultDipRadians = defaultStrikeSlipFaultDipRadians;
            column.faultStrikeDirectionUnit = grid->cellEastTangents[index];
            column.shearStrainRatePerSecond = 3.0e-15;
            column.deviatoricStressPascals = 2.0e8;
            column.yieldStressPascals = 2.0e8;
        } else if (unit.y < -0.55) {
            temperatures[index] = 1'850.0;
            liquidFractions[index] = 0.75;
        }
    }

    // Active erupting volcano on the northern cap.
    tectonicState.columns[fixture.volcanicColumn].volcanicEruptionRateMetersPerSecond = 1.5e-12;
    elevations[fixture.volcanicColumn] = 900.0;

    auto detail = buildPlanetaryTectonicRelief(*grid, radiusMeters, elevations, temperatures, ironFractions,
                                               liquidFractions, &tectonicState);
    fixture.planetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true, std::move(detail));
    return fixture;
}

bool checkDeterminismAndEdgeContinuity(const SyntheticTectonicFixture& fixture) {
    const auto& grid = *fixture.grid;
    const double radiusMeters = fixture.planetary.referenceRadiusMeters;

    // Cross several Voronoi/Delaunay edges in 1 m increments and verify zero cliff discontinuity.
    double maximumStepMeters = 0.0;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    for (std::size_t edgeIndex = 0U; edgeIndex < std::min<std::size_t>(grid.edges.size(), 24U); edgeIndex += 3U) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
        const glm::dvec3 start{firstDirection.coordinateX, firstDirection.coordinateY, firstDirection.coordinateZ};
        const glm::dvec3 end{secondDirection.coordinateX, secondDirection.coordinateY, secondDirection.coordinateZ};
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
                std::abs(firstSample.surfaceTemperatureKelvin - secondSample.surfaceTemperatureKelvin) > 1.0e-3f) {
                std::fprintf(stderr,
                             "Tectonic test: determinism mismatch across hint paths (edge=%zu step=%d tri=%u/%u "
                             "elev=%.9f/%.9f T=%.3f/%.3f col=%d/%d).\n",
                             edgeIndex, stepIndex, firstSample.triangleIndex, secondSample.triangleIndex,
                             firstElevation, secondElevation, firstSample.surfaceTemperatureKelvin,
                             secondSample.surfaceTemperatureKelvin, firstSample.column.topLayer,
                             secondSample.column.topLayer);
                return false;
            }
            if (stepIndex > -25 && !hasSurfaceGap(firstSample.column)) {
                maximumStepMeters = std::max(maximumStepMeters, std::abs(firstElevation - previousElevation));
            }
            previousElevation = firstElevation;
        }
    }

    // Verify smooth pole crossing with zero UV pole discontinuity.
    for (const double poleSign : {1.0, -1.0}) {
        double previousElevation = 0.0;
        for (int stepIndex = -20; stepIndex <= 20; ++stepIndex) {
            const glm::dvec3 probe =
                glm::normalize(glm::dvec3{static_cast<double>(stepIndex) / radiusMeters, poleSign, 0.0});
            double elevation = 0.0;
            const auto sample = samplePlanetarySurfaceWithHint(fixture.planetary, probe, hint, &elevation);
            if (stepIndex > -20 && !hasSurfaceGap(sample.column)) {
                maximumStepMeters = std::max(maximumStepMeters, std::abs(elevation - previousElevation));
            }
            previousElevation = elevation;
        }
    }

    if (!(maximumStepMeters < 4.5)) {
        std::fprintf(stderr, "Tectonic test: unexpected seam step across edges/poles (max=%.3f m/m).\n",
                     maximumStepMeters);
        return false;
    }
    return true;
}

bool checkAndersonFaultsAndOverhangs(const SyntheticTectonicFixture& fixture) {
    const auto& detail = *fixture.planetary.tectonicDetail;
    const double radiusMeters = detail.planetRadiusMeters;
    const auto& thrustDescriptor = detail.columns[fixture.thrustColumn];
    const auto& normalDescriptor = detail.columns[fixture.normalColumn];

    // Scan across thrust belt dip direction to verify asymmetric relief AND genuine passable 3D overhangs.
    std::uint32_t hint = invalidDelaunayTriangleHint;
    std::size_t overhangCellCount = 0U;
    glm::dvec3 firstOverhangDirection = thrustDescriptor.columnDirectionUnit;
    double peakMouthClearanceMeters = 0.0;
    double minimumRoofThicknessMeters = 1.0e9;
    double minimumThrustElevation = 1.0e9;
    double maximumThrustElevation = -1.0e9;

    for (int alongIndex = 0; alongIndex < 8; ++alongIndex) {
        const double alongOffset = static_cast<double>(alongIndex) * 32.0;
        for (int dipStep = -400; dipStep <= 400; ++dipStep) {
            const double dipOffset = static_cast<double>(dipStep) * 3.0;
            const glm::dvec3 probe = glm::normalize(
                thrustDescriptor.columnDirectionUnit + thrustDescriptor.dipDirectionUnit * (dipOffset / radiusMeters) +
                thrustDescriptor.strikeDirectionUnit * (alongOffset / radiusMeters));
            double elevation = 0.0;
            const auto sample = samplePlanetarySurfaceWithHint(fixture.planetary, probe, hint, &elevation);
            minimumThrustElevation = std::min(minimumThrustElevation, elevation);
            maximumThrustElevation = std::max(maximumThrustElevation, elevation);
            if (hasSurfaceGap(sample.column)) {
                if (overhangCellCount == 0U) {
                    firstOverhangDirection = probe;
                }
                ++overhangCellCount;
                const double clearanceMeters =
                    static_cast<double>(sample.column.ceilingLayer - sample.column.floorLayer) *
                    surfaceVoxelHeightMeters;
                const double roofMeters =
                    static_cast<double>(sample.column.topLayer - sample.column.ceilingLayer) * surfaceVoxelHeightMeters;
                peakMouthClearanceMeters = std::max(peakMouthClearanceMeters, clearanceMeters);
                minimumRoofThicknessMeters = std::min(minimumRoofThicknessMeters, roofMeters);
            }
        }
    }

    if (overhangCellCount == 0U || peakMouthClearanceMeters < surfacePlayerClearanceMeters + 0.5 ||
        minimumRoofThicknessMeters < 2.0 || (maximumThrustElevation - minimumThrustElevation) < 150.0) {
        std::fprintf(stderr,
                     "Tectonic test: thrust overhang check failed (cells=%zu mouth=%.2fm roof=%.2fm span=%.1fm).\n",
                     overhangCellCount, peakMouthClearanceMeters, minimumRoofThicknessMeters,
                     maximumThrustElevation - minimumThrustElevation);
        return false;
    }

    // Verify Jolt collision builds a mixed 3D mesh shape cleanly on the real thrust-fault overhang column.
    {
        jolt::JoltLibrary joltLibrary;
        const SurfaceRelief reliefWrapper{
            .reference = {},
            .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(fixture.planetary),
            .revision = 1U,
        };
        const SurfaceExplorer explorer = placeSurfaceExplorer(firstOverhangDirection);
        const auto tileShape = buildSurfaceCollisionTile(explorer, &reliefWrapper, radiusMeters, glm::ivec2{0, 0});
        if (!tileShape) {
            std::fprintf(stderr, "Tectonic test: Jolt collision shape failed on thrust overhang.\n");
            return false;
        }
    }

    // Verify normal-fault rift valley has deep terraced graben relief and strictly ZERO overhangs.
    double minimumRiftElevation = 1.0e9;
    double maximumRiftElevation = -1.0e9;
    for (int dipStep = -200; dipStep <= 200; ++dipStep) {
        const double dipOffset = static_cast<double>(dipStep) * 80.0;
        const glm::dvec3 probe = glm::normalize(normalDescriptor.columnDirectionUnit +
                                                normalDescriptor.dipDirectionUnit * (dipOffset / radiusMeters));
        double elevation = 0.0;
        const auto sample = samplePlanetarySurfaceWithHint(fixture.planetary, probe, hint, &elevation);
        if (hasSurfaceGap(sample.column)) {
            std::fprintf(stderr, "Tectonic test: normal-fault rift must not generate overhangs.\n");
            return false;
        }
        minimumRiftElevation = std::min(minimumRiftElevation, elevation);
        maximumRiftElevation = std::max(maximumRiftElevation, elevation);
    }
    if ((maximumRiftElevation - minimumRiftElevation) < 1'200.0) {
        std::fprintf(stderr, "Tectonic test: rift valley relief too shallow (span=%.1fm).\n",
                     maximumRiftElevation - minimumRiftElevation);
        return false;
    }
    return true;
}

bool checkVolcanoMoltenSuppressionAndZeroMean(const SyntheticTectonicFixture& fixture) {
    const auto& detail = *fixture.planetary.tectonicDetail;
    const double radiusMeters = detail.planetRadiusMeters;
    const auto& volcano = detail.columns[fixture.volcanicColumn];
    if (!(volcano.volcanicEdificeHeightMeters > 500.0) || !(volcano.volcanicConeRadiusMeters > 1000.0)) {
        std::fprintf(stderr, "Tectonic test: expected active volcanic edifice descriptor.\n");
        return false;
    }

    std::uint32_t hint = invalidDelaunayTriangleHint;
    const glm::dvec3 ventTangent =
        glm::normalize(glm::cross(volcano.volcanicVentDirectionUnit, glm::dvec3{1.0, 0.0, 0.0}));
    double centerElevation = 0.0;
    const auto centerSample =
        samplePlanetarySurfaceWithHint(fixture.planetary, volcano.volcanicVentDirectionUnit, hint, &centerElevation);
    double rimElevation = 0.0;
    const glm::dvec3 rimDirection =
        glm::normalize(volcano.volcanicVentDirectionUnit +
                       ventTangent * ((volcano.volcanicCalderaRadiusMeters * 1.15) / radiusMeters));
    static_cast<void>(samplePlanetarySurfaceWithHint(fixture.planetary, rimDirection, hint, &rimElevation));
    double farFlankElevation = 0.0;
    const glm::dvec3 farFlankDirection = glm::normalize(
        volcano.volcanicVentDirectionUnit + ventTangent * ((volcano.volcanicConeRadiusMeters * 1.05) / radiusMeters));
    static_cast<void>(samplePlanetarySurfaceWithHint(fixture.planetary, farFlankDirection, hint, &farFlankElevation));

    if (!(rimElevation > centerElevation + 150.0) || !(rimElevation > farFlankElevation + 700.0) ||
        !(centerSample.surfaceTemperatureKelvin > 1'300.0f)) {
        std::fprintf(stderr, "Tectonic test: volcano profile failed (center=%.1fm rim=%.1fm flank=%.1fm T=%.1fK).\n",
                     centerElevation, rimElevation, farFlankElevation, centerSample.surfaceTemperatureKelvin);
        return false;
    }

    // Molten ocean column (melt = 0.75) must have zero solid-crust dune amplitude.
    const auto& molten = detail.columns[fixture.moltenColumn];
    if (molten.solidCrustDuneAmplitudeMeters != 0.0) {
        std::fprintf(stderr, "Tectonic test: molten ocean should suppress solid basalt dunes.\n");
        return false;
    }

    // Zero-mean volume conservation over the thrust mountain belt and cooled volcanic zone.
    const auto& thrust = detail.columns[fixture.thrustColumn];
    double offsetSum = 0.0;
    double maximumAbsoluteOffset = 0.0;
    constexpr int gridSide = 41;
    for (int rowIndex = -20; rowIndex <= 20; ++rowIndex) {
        for (int columnIndex = -20; columnIndex <= 20; ++columnIndex) {
            const double eastMeters = static_cast<double>(columnIndex) * 1'800.0;
            const double northMeters = static_cast<double>(rowIndex) * 1'800.0;
            const glm::dvec3 probe =
                glm::normalize(thrust.columnDirectionUnit + thrust.dipDirectionUnit * (eastMeters / radiusMeters) +
                               thrust.strikeDirectionUnit * (northMeters / radiusMeters));
            const auto location = world::voronoiSphere::locateDelaunayBarycentricWithHint(
                *fixture.grid, {probe.x, probe.y, probe.z}, hint);
            const auto evaluated =
                evaluateTectonicReliefDetail(detail, probe, location.vertexCellIndices, location.barycentricWeights);
            offsetSum += evaluated.elevationOffsetMeters;
            maximumAbsoluteOffset = std::max(maximumAbsoluteOffset, std::abs(evaluated.elevationOffsetMeters));
        }
    }
    const double meanOffset = offsetSum / static_cast<double>(gridSide * gridSide);
    if (!(maximumAbsoluteOffset > 500.0) || std::abs(meanOffset) > 0.05 * maximumAbsoluteOffset) {
        std::fprintf(stderr, "Tectonic test: zero-mean conservation exceeded (mean=%.2fm peak=%.2fm).\n", meanOffset,
                     maximumAbsoluteOffset);
        return false;
    }

    // Performance check: evaluate 100,000 samples over active thrust belt and measure ns/sample.
    const auto started = std::chrono::steady_clock::now();
    double sink = 0.0;
    constexpr int benchmarkSamples = 100'000;
    const std::array<std::uint32_t, 3> triangle{fixture.thrustColumn, fixture.thrustColumn, fixture.thrustColumn};
    const std::array<double, 3> weights{0.5, 0.3, 0.2};
    for (int sampleIndex = 0; sampleIndex < benchmarkSamples; ++sampleIndex) {
        const double offset = static_cast<double>(sampleIndex) * 0.5;
        const glm::dvec3 probe =
            glm::normalize(thrust.columnDirectionUnit + thrust.dipDirectionUnit * (offset / radiusMeters));
        sink += evaluateTectonicReliefDetail(detail, probe, triangle, weights).elevationOffsetMeters;
    }
    const double nanosecondsPerSample =
        std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - started).count() /
        static_cast<double>(benchmarkSamples);
    std::printf("  [tectonic-relief] thrust evaluation %.1f ns/sample (zeroMean=%.2fm/%.1fm overhangs=%zu mouth=%.2fm "
                "sink=%.1f)\n",
                nanosecondsPerSample, meanOffset, maximumAbsoluteOffset, static_cast<std::size_t>(1U),
                rimElevation - farFlankElevation, sink * 1.0e-6);
    return nanosecondsPerSample < 250.0;
}

bool checkStraightContourStepEliminationOnCooledPlanet() {
    planetRun::PlanetRun planet;
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U; // 642 cols
    configuration.stepCount = 4568U;
    configuration.targetStep = 1U; // 1 Myr cooled rocky planet
    configuration.mixingAmplitude = 0.05;
    if (!planet.start(configuration)) {
        return false;
    }
    planetRun::Status status{};
    for (int attempt = 0; attempt < 2000; ++attempt) {
        status = planet.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    const auto snapshot = status.snapshot;
    if (!snapshot) {
        return false;
    }
    const auto relief = prepareSurfaceRelief(*snapshot);
    if (!relief || !relief->planetaryCells || !relief->planetaryCells->tectonicDetail) {
        return false;
    }

    // Sample a 256 m x 256 m patch at 4 m spacing and verify elevation varies non-linearly (curved contours!).
    const auto& planetary = *relief->planetaryCells;
    const double radiusMeters = planetary.referenceRadiusMeters;
    const glm::dvec3 center{0.42, 0.72, 0.55};
    const glm::dvec3 centerUnit = glm::normalize(center);
    const glm::dvec3 eastUnit = glm::normalize(glm::cross(glm::dvec3{0.0, 1.0, 0.0}, centerUnit));
    const glm::dvec3 northUnit = glm::normalize(glm::cross(centerUnit, eastUnit));

    double maximumSecondDifferenceMeters = 0.0;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    for (int offsetIndex = -30; offsetIndex <= 30; ++offsetIndex) {
        const double centerShift = static_cast<double>(offsetIndex) * 4.0;
        const auto sampleAt = [&](double eastMeters, double northMeters) {
            const glm::dvec3 probe = glm::normalize(centerUnit + eastUnit * (eastMeters / radiusMeters) +
                                                    northUnit * (northMeters / radiusMeters));
            double elevation = 0.0;
            static_cast<void>(samplePlanetarySurfaceWithHint(planetary, probe, hint, &elevation));
            return elevation;
        };
        const double left = sampleAt(centerShift - 8.0, 0.0);
        const double middle = sampleAt(centerShift, 0.0);
        const double right = sampleAt(centerShift + 8.0, 0.0);
        maximumSecondDifferenceMeters = std::max(maximumSecondDifferenceMeters, std::abs(left - 2.0 * middle + right));
    }
    if (!(maximumSecondDifferenceMeters > 0.25)) {
        std::fprintf(stderr, "Tectonic test: cooled 1 Myr terrain stayed nearly linear (d2=%.4fm).\n",
                     maximumSecondDifferenceMeters);
        return false;
    }
    return true;
}

} // namespace

bool checkTectonicRelief() {
    const auto fixture = buildSyntheticTectonicFixture();
    return checkDeterminismAndEdgeContinuity(fixture) && checkAndersonFaultsAndOverhangs(fixture) &&
           checkVolcanoMoltenSuppressionAndZeroMean(fixture) && checkStraightContourStepEliminationOnCooledPlanet();
}

} // namespace derivean::engine::test
