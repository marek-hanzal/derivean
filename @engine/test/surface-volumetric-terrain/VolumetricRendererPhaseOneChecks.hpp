#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricShallowWaterAndAnchorParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/BuildVolumetricTerrainBrick.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/PlanVolumetricTerrainBricks.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "terrain-archetypes/schema/ArchetypeIdentifier.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <memory>

namespace derivean::engine::test::volumetricRendererPhaseOne {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceVolumetricTerrain;
using namespace derivean::engine::test::volumetricFixtures;

[[nodiscard]] inline bool checkMoltenLiveFlowThermalParityAndSlabReliefPreservation() {
    const SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    auto moltenPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                     .baseElevationMeters = 145.0,
                                                                     .eastSlopeGradient = 0.0,
                                                                     .surfaceTemperatureKelvin = 1652.0f,
                                                                     .liquidMassFraction = 0.92f,
                                                                     .hasAuthoritativeMoltenSurface = true,
                                                                 });

    const glm::dvec3 originDirectionUnit = glm::normalize(surfaceDirectionToWorld(explorer, {0.0, 1.0, 0.0}));
    auto cooledFlow = volumetricShallowWaterParity::makeTestSurfaceFlowPatch(
        explorer, originDirectionUnit, SurfaceFlowFluidKind::Magma, 145.0, 0.35f, 1171.0f, 7U, false);
    cooledFlow->halfExtentMeters = 64.0;
    cooledFlow->cellSpacingMeters = 2.0;
    cooledFlow->edgeBlendMarginMeters = 4.0;
    cooledFlow->minimumNormalDot = std::cos(96.0 / testEarthRadiusMeters);
    cooledFlow->gridSideCells = 64U;
    constexpr std::size_t cellCount = 64U * 64U;
    cooledFlow->surfaceElevationMeters.assign(cellCount, 145.0);
    cooledFlow->temperatureKelvin.assign(cellCount, 1171.0f);
    cooledFlow->bulkTemperatureKelvin.assign(cellCount, 1171.0f);
    cooledFlow->liquidMassFraction.assign(cellCount, 0.30f);
    cooledFlow->mobileDepthMeters.assign(cellCount, 0.35f);
    cooledFlow->accretedBedThicknessMeters.assign(cellCount, 0.0f);
    cooledFlow->matteAlbedoRgb.assign(cellCount, glm::vec3{0.05f, 0.04f, 0.04f});
    cooledFlow->initialWaterMask.assign(cellCount, 0U);

    const SurfaceRelief cooledRelief{
        .planetaryCells = moltenPlanet,
        .localFlow = cooledFlow,
        .baseRevision = 1U,
        .revision = 7U,
    };

    std::uint32_t hintBandB = invalidDelaunayTriangleHint;
    const core::Vector3Double originDirectionCore{originDirectionUnit.x, originDirectionUnit.y, originDirectionUnit.z};
    const terrainArchetypes::WorldArchetypeContext bandBContext =
        terrainArchetypes::sampleWorldArchetypeContextFromPlanetaryReliefDirect(
            *moltenPlanet, originDirectionCore, testEarthRadiusMeters, hintBandB, nullptr, nullptr, &cooledRelief);

    std::uint32_t hintBandA = invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext bandAColumn =
        sampleVolumetricTerrainColumn(explorer, *moltenPlanet, testEarthRadiusMeters, {0.0, 0.0}, hintBandA, 0.25, 1.0,
                                      nullptr, nullptr, &cooledRelief);
    const VolumetricTerrainColumnGrid bandAGrid =
        sampleVolumetricTerrainColumnGrid(explorer, *moltenPlanet, testEarthRadiusMeters, 0, 0, 4U, &cooledRelief);
    const std::size_t originSlot =
        static_cast<std::size_t>(volumetricBrickApronCells) * bandAGrid.cornerCountPerSide + volumetricBrickApronCells;
    const VolumetricTerrainColumnContext& bandAGridCorner = bandAGrid.cornerColumns[originSlot];
    const VolumetricTerrainMatterSample bandAMatter =
        evaluateVolumetricTerrainMatter(bandAColumn, {0.0, bandAColumn.solidBedElevationMeters, 0.0}, {0.0, 1.0, 0.0});

    // Verify sculpted MoltenSilicateOcean slab relief is preserved (not wiped flat to a constant 145.0 m plane).
    double minimumBedElevationMeters = std::numeric_limits<double>::infinity();
    double maximumBedElevationMeters = -std::numeric_limits<double>::infinity();
    for (int sampleSouth = -16; sampleSouth <= 16; sampleSouth += 4) {
        for (int sampleEast = -16; sampleEast <= 16; sampleEast += 4) {
            const VolumetricTerrainColumnContext probeColumn =
                sampleVolumetricTerrainColumn(explorer, *moltenPlanet, testEarthRadiusMeters,
                                              {static_cast<double>(sampleEast), static_cast<double>(sampleSouth)},
                                              hintBandA, 0.25, 1.0, nullptr, nullptr, &cooledRelief);
            minimumBedElevationMeters = std::min(minimumBedElevationMeters, probeColumn.solidBedElevationMeters);
            maximumBedElevationMeters = std::max(maximumBedElevationMeters, probeColumn.solidBedElevationMeters);
        }
    }
    const double preservedReliefSpanMeters = maximumBedElevationMeters - minimumBedElevationMeters;

    const double columnDeltaKelvin =
        std::abs(static_cast<double>(bandAColumn.archetypeTemperatureKelvin) - bandBContext.surfaceTemperatureKelvin);
    const double gridArchetypeDeltaKelvin = std::abs(bandAGridCorner.archetypeWorldContext.surfaceTemperatureKelvin -
                                                     bandBContext.surfaceTemperatureKelvin);
    const double gridSurfaceDeltaKelvin = std::abs(static_cast<double>(bandAGridCorner.archetypeTemperatureKelvin) -
                                                   bandBContext.surfaceTemperatureKelvin);
    const double matterDeltaKelvin =
        std::abs(static_cast<double>(bandAMatter.surfaceTemperatureKelvin) - bandBContext.surfaceTemperatureKelvin);

    const bool passed = bandAColumn.primaryArchetype == terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean &&
                        std::abs(bandBContext.surfaceTemperatureKelvin - 1171.0) < 1.0 && columnDeltaKelvin < 1.0 &&
                        gridArchetypeDeltaKelvin < 1.0 && gridSurfaceDeltaKelvin < 1.0 && matterDeltaKelvin < 1.0 &&
                        preservedReliefSpanMeters > 0.05;
    std::printf("[volumetric-terrain] f1-magma-thermal-parity bandB=%.1fK bandACol=%.1fK bandAGrid=%.1fK "
                "bandAMatter=%.1fK reliefSpan=%.3f m pass=%d\n",
                bandBContext.surfaceTemperatureKelvin, bandAColumn.archetypeTemperatureKelvin,
                bandAGridCorner.archetypeTemperatureKelvin, bandAMatter.surfaceTemperatureKelvin,
                preservedReliefSpanMeters, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkZeroHalfCellHorizontalOverhang() {
    const SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    const auto flatPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                         .baseElevationMeters = 120.13,
                                                                         .eastSlopeGradient = 0.0,
                                                                     });
    const auto slopedPlanet = buildSyntheticVolumetricPlanet(explorer, SyntheticVolumetricPlanetConfiguration{
                                                                           .baseElevationMeters = 120.13,
                                                                           .eastSlopeGradient = 0.75,
                                                                       });
    constexpr std::uint8_t allCoarseEdgesMask = surfaceExplorer::westCoarseEdge | surfaceExplorer::eastCoarseEdge |
                                                surfaceExplorer::northCoarseEdge | surfaceExplorer::southCoarseEdge;
    double maximumOverhangMeters = 0.0;
    double maximumBorderSpanGapMeters = 0.0;
    std::uint32_t checkedBricks = 0U;

    const auto inspectPlanetEdge = [&](const char* label, const PlanetarySurfaceRelief& planetary,
                                       std::uint32_t brickEdgeMeters, std::uint8_t coarseEdgesMask) {
        const VolumetricTerrainColumnGrid grid =
            sampleVolumetricTerrainColumnGrid(explorer, planetary, testEarthRadiusMeters, 0, 0, brickEdgeMeters);
        const double minimumEast = 0.0;
        const double maximumEast = static_cast<double>(brickEdgeMeters);
        const double minimumSouth = 0.0;
        const double maximumSouth = static_cast<double>(brickEdgeMeters);
        double observedMinimumEast = std::numeric_limits<double>::infinity();
        double observedMaximumEast = -std::numeric_limits<double>::infinity();
        double observedMinimumSouth = std::numeric_limits<double>::infinity();
        double observedMaximumSouth = -std::numeric_limits<double>::infinity();
        double localOverhang = 0.0;

        for (VolumetricTerrainBrickKey key : planVolumetricTerrainBricksFromColumnGrid(grid, 0U)) {
            key.coarseEdgesMask = coarseEdgesMask;
            const VolumetricTerrainBrickMesh mesh = buildVolumetricTerrainBrickMesh(grid, key);
            if (mesh.empty || mesh.surfaceVertexCount == 0U) {
                continue;
            }
            ++checkedBricks;
            for (std::size_t index = 0U; index < mesh.surfaceVertexCount; ++index) {
                const glm::vec3 position = mesh.vertices[index].positionChartMeters;
                const double east = static_cast<double>(position.x);
                const double south = static_cast<double>(position.z);
                observedMinimumEast = std::min(observedMinimumEast, east);
                observedMaximumEast = std::max(observedMaximumEast, east);
                observedMinimumSouth = std::min(observedMinimumSouth, south);
                observedMaximumSouth = std::max(observedMaximumSouth, south);
                const double vertexOverhang =
                    std::max({minimumEast - east, east - maximumEast, minimumSouth - south, south - maximumSouth, 0.0});
                localOverhang = std::max(localOverhang, vertexOverhang);
                maximumOverhangMeters = std::max(maximumOverhangMeters, vertexOverhang);
            }
        }
        if (std::isfinite(observedMinimumEast) && std::isfinite(observedMaximumEast)) {
            const double localSpanGap = std::max(
                {std::abs(observedMinimumEast - minimumEast), std::abs(observedMaximumEast - maximumEast),
                 std::abs(observedMinimumSouth - minimumSouth), std::abs(observedMaximumSouth - maximumSouth)});
            maximumBorderSpanGapMeters = std::max(maximumBorderSpanGapMeters, localSpanGap);
            if (localOverhang > 1.0e-4 || localSpanGap > 1.0e-4) {
                std::printf("  [f1-overhang-detail] %s edge=%u mask=0x%x X=[%.4f, %.4f] Z=[%.4f, %.4f]\n", label,
                            brickEdgeMeters, static_cast<unsigned>(coarseEdgesMask), observedMinimumEast,
                            observedMaximumEast, observedMinimumSouth, observedMaximumSouth);
            }
        }
    };

    for (const std::uint32_t brickEdgeMeters : {4U, 64U, 256U}) {
        inspectPlanetEdge("flat-unmasked", *flatPlanet, brickEdgeMeters, 0U);
        inspectPlanetEdge("flat-masked", *flatPlanet, brickEdgeMeters, allCoarseEdgesMask);
        inspectPlanetEdge("sloped-masked", *slopedPlanet, brickEdgeMeters, allCoarseEdgesMask);
    }

    const bool passed = checkedBricks >= 9U && maximumOverhangMeters < 1.0e-4 && maximumBorderSpanGapMeters < 1.0e-4;
    std::printf("[volumetric-terrain] f1-zero-overhang bricks=%u maxOverhang=%.3e m maxSpanGap=%.3e m pass=%d\n",
                checkedBricks, maximumOverhangMeters, maximumBorderSpanGapMeters, passed ? 1 : 0);
    return passed;
}

[[nodiscard]] inline bool checkRendererPhaseOneVolumetricContracts() {
    const bool thermalPassed = checkMoltenLiveFlowThermalParityAndSlabReliefPreservation();
    const bool overhangPassed = checkZeroHalfCellHorizontalOverhang();
    return thermalPassed && overhangPassed;
}

} // namespace derivean::engine::test::volumetricRendererPhaseOne
