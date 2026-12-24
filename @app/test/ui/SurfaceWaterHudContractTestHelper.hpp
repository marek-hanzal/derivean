#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet/fn/SampleSurfaceExplorerSkinTemperature.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <string>
#include <vector>

namespace derivean::application::test {

[[nodiscard]] inline std::shared_ptr<engine::surfaceExplorer::LocalSurfaceFlowSnapshot> makeActiveWaterFlowPatchAt(
    const glm::dvec3& centerDirectionUnit, double planetRadiusMeters, float mobileDepthMeters,
    float temperatureKelvin) {
    using namespace engine::surfaceExplorer;
    const glm::dvec3 referenceAxis =
        std::abs(centerDirectionUnit.y) < 0.95 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 eastAxis = glm::normalize(glm::cross(referenceAxis, centerDirectionUnit));
    const glm::dvec3 southAxis = glm::normalize(glm::cross(centerDirectionUnit, eastAxis));
    constexpr std::uint32_t sideCells = 8U;
    constexpr std::size_t totalCells = static_cast<std::size_t>(sideCells) * static_cast<std::size_t>(sideCells);
    auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
    patch->centerDirectionUnit = centerDirectionUnit;
    patch->eastAxisUnit = eastAxis;
    patch->southAxisUnit = southAxis;
    patch->planetRadiusMeters = planetRadiusMeters;
    patch->minimumNormalDot = 0.99;
    patch->gridSideCells = sideCells;
    patch->cellSpacingMeters = 2.0;
    patch->halfExtentMeters = 8.0;
    patch->edgeBlendMarginMeters = 2.0;
    patch->fluidKind = SurfaceFlowFluidKind::Water;
    patch->hasActiveMobileFlow = true;
    patch->surfaceElevationMeters.assign(totalCells, 0.0);
    patch->temperatureKelvin.assign(totalCells, temperatureKelvin);
    patch->bulkTemperatureKelvin.assign(totalCells, temperatureKelvin);
    patch->liquidMassFraction.assign(totalCells, 1.0f);
    patch->mobileDepthMeters.assign(totalCells, mobileDepthMeters);
    patch->accretedBedThicknessMeters.assign(totalCells, 0.0f);
    patch->matteAlbedoRgb.assign(totalCells, glm::vec3{0.05f, 0.12f, 0.18f});
    patch->initialWaterMask.assign(totalCells, 1U);
    return patch;
}

// Verifies local surface HUD depth & sea-ice contract across dry coastal land (+186 m ASL inside a wet-centroid cell),
// shallow coast (1.8 m water under active SWE), and deep ocean (2.37 km liquid & 1.66 km frozen under active 16 m
// SWE-capped local flow patch).
[[nodiscard]] inline bool verifyDryCoastalLandVsOceanHudContract(ui::DiagnosticHud& desktop, DesktopScene& scene) {
    using namespace engine::surfaceExplorer;
    const auto baseStatus = scene.planet.read();
    if (!baseStatus.snapshot || baseStatus.snapshot->columns() == nullptr ||
        baseStatus.snapshot->columns()->grid == nullptr || baseStatus.snapshot->columns()->grid->triangles.empty()) {
        std::fprintf(stderr, "[ui-test] Missing snapshot grid for surface water/ice HUD verification.\n");
        return false;
    }
    const auto& baseColumns = *baseStatus.snapshot->columns();
    const auto& grid = *baseColumns.grid;
    const std::size_t cellCount = baseColumns.columnCount();
    const auto& coastalTriangle = grid.triangles.front();
    const std::uint32_t wetFrozenCell = coastalTriangle.vertexIndices[0U];
    const std::uint32_t dryFirstCell = coastalTriangle.vertexIndices[1U];
    const std::uint32_t drySecondCell = coastalTriangle.vertexIndices[2U];
    std::uint32_t shallowCoastCell = cellCount;
    std::uint32_t deepLiquidOceanCell = cellCount;
    for (std::uint32_t candidate = 0U; candidate < cellCount; ++candidate) {
        if (candidate == wetFrozenCell || candidate == dryFirstCell || candidate == drySecondCell) {
            continue;
        }
        if (shallowCoastCell == cellCount) {
            shallowCoastCell = candidate;
        } else {
            deepLiquidOceanCell = candidate;
            break;
        }
    }
    if (shallowCoastCell >= cellCount || deepLiquidOceanCell >= cellCount) {
        return false;
    }

    auto mutatedColumns = std::make_shared<simulation::planetColumns::PlanetColumns>(baseColumns);
    std::fill(mutatedColumns->waterMassKilograms.begin(), mutatedColumns->waterMassKilograms.end(), 0.0);
    std::fill(mutatedColumns->surfaceIceFraction.begin(), mutatedColumns->surfaceIceFraction.end(), 0.0);
    const auto assignColumnWater = [&](std::uint32_t cellIndex, double depthMeters, double iceFraction) {
        mutatedColumns->waterMassKilograms[cellIndex] =
            depthMeters * grid.cellAreasSquareMeters[cellIndex] *
            simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
        mutatedColumns->surfaceIceFraction[cellIndex] = iceFraction;
    };
    assignColumnWater(wetFrozenCell, 1660.0, 1.0);
    assignColumnWater(shallowCoastCell, 1.8, 0.0);
    assignColumnWater(deepLiquidOceanCell, 2370.0, 0.0);
    auto mutatedSample = std::make_shared<engine::planetRun::PlanetSample>(*baseStatus.snapshot->sample);
    mutatedSample->columns = mutatedColumns;
    auto mutatedSnapshot = std::make_shared<engine::planetRun::Snapshot>(*baseStatus.snapshot, mutatedSample);

    const double radiusMeters = mutatedSnapshot->reference.meanSurfaceRadiusMeters;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = baseColumns.grid;
    planetary->planetSeed = 42U;
    planetary->referenceRadiusMeters = radiusMeters;
    planetary->cellElevationsMeters.assign(cellCount, 1523.0);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(1523.0));
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 265.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.16f, 0.14f, 0.12f});
    planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
    planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
    const auto assignPlanetaryOceanCell = [&](std::uint32_t cellIndex, double depthMeters, float iceFraction,
                                              float iceThicknessMeters) {
        planetary->cellElevationsMeters[cellIndex] = -depthMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(-depthMeters);
        planetary->hydrosphere.cellWaterDepthMeters[cellIndex] = static_cast<float>(depthMeters);
        planetary->hydrosphere.cellSurfaceIceFraction[cellIndex] = iceFraction;
        planetary->hydrosphere.cellSeaIceThicknessMeters[cellIndex] = iceThicknessMeters;
    };
    assignPlanetaryOceanCell(wetFrozenCell, 1660.0, 1.0f, 2.0f);
    assignPlanetaryOceanCell(shallowCoastCell, 1.8, 0.0f, 0.0f);
    assignPlanetaryOceanCell(deepLiquidOceanCell, 2370.0, 0.0f, 0.0f);
    refreshPlanetarySurfaceReliefBounds(*planetary);

    const auto toGlmDirection = [](const core::Vector3Double& vector) noexcept {
        return glm::dvec3{vector.coordinateX, vector.coordinateY, vector.coordinateZ};
    };
    const glm::dvec3 dryCoastDirection = glm::normalize(0.42 * toGlmDirection(grid.cellDirections[wetFrozenCell]) +
                                                        0.29 * toGlmDirection(grid.cellDirections[dryFirstCell]) +
                                                        0.29 * toGlmDirection(grid.cellDirections[drySecondCell]));
    const std::uint32_t nearestCellAtDryCoast =
        world::voronoiSphere::locateVoronoiCell(grid, {dryCoastDirection.x, dryCoastDirection.y, dryCoastDirection.z});
    if (nearestCellAtDryCoast != wetFrozenCell) {
        std::fprintf(stderr, "[ui-test] Expected dry coastal probe to fall inside wet Voronoi cell %u (got %u).\n",
                     wetFrozenCell, nearestCellAtDryCoast);
        return false;
    }

    const auto readHudStatusAt = [&](const glm::dvec3& unitDirection,
                                     std::shared_ptr<LocalSurfaceFlowSnapshot> activeFlowPatch,
                                     double& groundElevationOut, double& waterDepthOut, double& seaIceFractionOut,
                                     double* sampledEffectiveDepthOut = nullptr) -> std::string {
        auto relief = std::make_shared<SurfaceRelief>();
        relief->reference = makeSurfaceVoxelColumn(0.0);
        relief->planetaryCells = planetary;
        relief->localFlow = std::move(activeFlowPatch);
        if (sampledEffectiveDepthOut != nullptr) {
            std::uint32_t hint = invalidDelaunayTriangleHint;
            const auto sample = sampleSurfaceReliefWithHint(*relief, unitDirection, hint);
            *sampledEffectiveDepthOut = sample.oceanSurfaceDecomposition.effectiveWaterDepthMeters;
        }
        PlanetFrame frame{};
        frame.status = baseStatus;
        frame.status.snapshot = mutatedSnapshot;
        frame.selection = engine::planetView::Reading{
            .occupied = true,
            .temperatureKelvin = 265.0,
            .ironMassFraction = 0.08,
            .liquidMassFraction = 0.0,
        };
        frame.surface.active = true;
        frame.surface.relief = relief;
        frame.surface.explorer = relocateSurfaceExplorer({}, unitDirection, radiusMeters);
        refreshSurfaceGroundReadings(frame.surface, radiusMeters);
        groundElevationOut = frame.surface.groundElevationMeters;
        waterDepthOut = frame.surface.surfaceWaterDepthMeters;
        seaIceFractionOut = frame.surface.surfaceSeaIceFraction;
        desktop.updatePlanet(frame);
        auto* statusElement = desktop.document()->GetElementById("localTerrainStatus");
        return statusElement != nullptr ? statusElement->GetInnerRML() : std::string{};
    };

    const float shallowWaterPatchDepthCapMeters =
        static_cast<float>(engine::surfaceFlowPatch::defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters);
    const glm::dvec3 frozenDirection = toGlmDirection(grid.cellDirections[wetFrozenCell]);
    const glm::dvec3 shallowDirection = toGlmDirection(grid.cellDirections[shallowCoastCell]);
    const glm::dvec3 deepOceanDirection = toGlmDirection(grid.cellDirections[deepLiquidOceanCell]);

    double dryGroundMeters = 0.0, dryWaterDepth = -1.0, drySeaIceFraction = -1.0;
    const std::string dryCoastStatus =
        readHudStatusAt(dryCoastDirection, nullptr, dryGroundMeters, dryWaterDepth, drySeaIceFraction);

    double shallowGroundMeters = 0.0, shallowWaterDepth = -1.0, shallowSeaIceFraction = -1.0;
    const std::string shallowCoastStatus =
        readHudStatusAt(shallowDirection, makeActiveWaterFlowPatchAt(shallowDirection, radiusMeters, 1.8f, 285.0f),
                        shallowGroundMeters, shallowWaterDepth, shallowSeaIceFraction);

    double deepGroundMeters = 0.0, deepWaterDepth = -1.0, deepSeaIceFraction = -1.0, deepEffectiveDepth = -1.0;
    const std::string deepOceanStatus = readHudStatusAt(
        deepOceanDirection,
        makeActiveWaterFlowPatchAt(deepOceanDirection, radiusMeters, shallowWaterPatchDepthCapMeters, 285.0f),
        deepGroundMeters, deepWaterDepth, deepSeaIceFraction, &deepEffectiveDepth);

    double frozenGroundMeters = 0.0, frozenWaterDepth = -1.0, frozenSeaIceFraction = -1.0, frozenEffectiveDepth = -1.0;
    const std::string frozenOceanStatus = readHudStatusAt(
        frozenDirection,
        makeActiveWaterFlowPatchAt(frozenDirection, radiusMeters, shallowWaterPatchDepthCapMeters, 271.5f),
        frozenGroundMeters, frozenWaterDepth, frozenSeaIceFraction, &frozenEffectiveDepth);

    const bool dryLandClean = dryGroundMeters > 180.0 && dryWaterDepth == 0.0 && drySeaIceFraction == 0.0 &&
                              dryCoastStatus.find("water") == std::string::npos &&
                              dryCoastStatus.find("ice") == std::string::npos;
    const bool shallowCoastAccurate = std::abs(shallowWaterDepth - 1.8) < 1.0e-3 && shallowSeaIceFraction == 0.0 &&
                                      shallowCoastStatus.find("1.8 m water") != std::string::npos &&
                                      shallowCoastStatus.find("ice") == std::string::npos;
    const bool deepOceanAccurate =
        std::abs(deepEffectiveDepth - static_cast<double>(shallowWaterPatchDepthCapMeters)) < 1.0e-3 &&
        std::abs(deepWaterDepth - 2370.0) < 1.0 && deepSeaIceFraction == 0.0 &&
        deepOceanStatus.find("2.37 km water") != std::string::npos &&
        deepOceanStatus.find("16.0 m water") == std::string::npos && deepOceanStatus.find("ice") == std::string::npos;
    const bool frozenOceanAccurate =
        std::abs(frozenEffectiveDepth - static_cast<double>(shallowWaterPatchDepthCapMeters)) < 1.0e-3 &&
        std::abs(frozenWaterDepth - 1660.0) < 1.0 && frozenSeaIceFraction > 0.99 &&
        frozenOceanStatus.find("1.66 km water") != std::string::npos &&
        frozenOceanStatus.find("16.0 m water") == std::string::npos &&
        frozenOceanStatus.find("100% ice") != std::string::npos;
    if (!dryLandClean || !shallowCoastAccurate || !deepOceanAccurate || !frozenOceanAccurate) {
        std::fprintf(
            stderr,
            "[ui-test] Surface water/ice HUD accuracy failed: dry='%s' (elevation=%.1f depth=%.2f ice=%.2f) "
            "shallow='%s' (depth=%.2f ice=%.2f) deep='%s' (depth=%.2f effectiveDepth=%.2f ice=%.2f) frozen='%s' "
            "(depth=%.2f effectiveDepth=%.2f ice=%.2f)\n",
            dryCoastStatus.c_str(), dryGroundMeters, dryWaterDepth, drySeaIceFraction, shallowCoastStatus.c_str(),
            shallowWaterDepth, shallowSeaIceFraction, deepOceanStatus.c_str(), deepWaterDepth, deepEffectiveDepth,
            deepSeaIceFraction, frozenOceanStatus.c_str(), frozenWaterDepth, frozenEffectiveDepth,
            frozenSeaIceFraction);
        return false;
    }
    return true;
}

} // namespace derivean::application::test
