#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "planet-surface-navigation/fn/PickMapDestination.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "thermal-globe/GlobeProjectionChecks.hpp"
#include "thermal-globe/HydrostaticLayerChecks.hpp"
#include "thermal-globe/MaterialLayerChecks.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::application::test {

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobeMapLayers(const engine::camera::CameraState& camera, std::uint32_t width, std::uint32_t height,
                                 const RenderFrame& renderFrame, const ReadPixel& readPixel,
                                 const UnmapPixels& unmapPixels) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    const auto direction = glm::normalize(engine::camera::computeActiveCameraPosition(camera));
    const auto grid = buildGlobeTestGrid();
    if (!grid) {
        return false;
    }
    auto map = render::world::buildPlanetSurfaceMap(grid, 1U, 1U, 1U);
    // readPixel(0, 0) samples the pixel just right and below the viewport center on an even target.
    // On a panel seam its ray can have a different owner from the exact central ray.
    const float aspectRatio = static_cast<float>(width) / height;
    const glm::vec2 pixelCenter{(width / 2U + 0.5f) / width, (height / 2U + 0.5f) / height};
    const auto readsLandingCell = [&](const engine::camera::CameraState& view,
                                      engine::camera::OrbitalDiagnosticOverlayMode mode) {
        const auto landing = pickMapDestination(view, pixelCenter, aspectRatio, map.inventory.get());
        if (!landing || !renderFrame(view, &map, false, std::nullopt, mode)) {
            return false;
        }
        const auto cell = render::world::isHydrostaticLayer(mode)
                              ? 0U
                              : world::locateSurfaceCell(*map.grid, {landing->x, landing->y, landing->z});
        const auto* layer = render::world::selectPlanetSurfaceMapLayer(map, mode);
        if (!layer || cell >= layer->colors.size()) {
            unmapPixels();
            return false;
        }
        const auto expected = layer->colors[cell] * 255.0f;
        const auto pixel = readPixel(0, 0);
        unmapPixels();
        const bool matches = std::abs(pixel[0] - expected.r) < 2.0f && std::abs(pixel[1] - expected.g) < 2.0f &&
                             std::abs(pixel[2] - expected.b) < 2.0f;
        if (!matches) {
            std::fprintf(stderr, "Cell %u layer %u flat %d got %d,%d,%d expected %.2f,%.2f,%.2f (tolerance 2)\n", cell,
                         static_cast<unsigned>(mode), view.orbitalFlatMapEnabled, pixel[0], pixel[1], pixel[2],
                         expected.r, expected.g, expected.b);
        }
        return matches;
    };
    auto flatCamera = camera;
    flatCamera.orbitalFlatMapEnabled = true;
    flatCamera.orbitalFlatCenterLongitudeRadians = std::atan2(-direction.z, direction.x);
    flatCamera.orbitalFlatCenterLatitudeRadians = std::asin(direction.y);
    const bool cellMatches = readsLandingCell(camera, CellArea) && readsLandingCell(flatCamera, CellArea);
    std::printf("[globe-legend] CPU cell area matches sphere and flat map (%s)\n", cellMatches ? "PASS" : "FAIL");

    const bool volumeMatches = render::world::setVolumeDepth(map, grid->planetRadiusMeters) &&
                               readsLandingCell(camera, CellVolume) && readsLandingCell(flatCamera, CellVolume) &&
                               verifyOuterVolumeSlice(map) && readsLandingCell(camera, CellVolume) &&
                               readsLandingCell(flatCamera, CellVolume);
    std::printf("[globe-volume] center and outer layer match both projections (%s)\n", volumeMatches ? "PASS" : "FAIL");

    const bool materialMatches = verifyMaterialLayers(map, [&](auto mode) {
        return readsLandingCell(camera, mode) && readsLandingCell(flatCamera, mode);
    });
    std::printf("[globe-material] material, density and energy on both projections (%s)\n",
                materialMatches ? "PASS" : "FAIL");

    // With no interval the globe must draw the same sphere as the natural view. A measured
    // zero uses the energy palette, and a damaged layer must fail instead of falling back.
    if (!renderFrame(camera, &map, false, std::nullopt, NaturalSurface)) {
        return false;
    }
    const auto reference = readPixel(0, 0);
    unmapPixels();
    if (!renderFrame(camera, &map, false, std::nullopt, SolarEnergy)) {
        return false;
    }
    const bool referenceVisible = readPixel(0, 0) == reference;
    unmapPixels();
    std::vector<double> samples(grid->totalCellCount);
    map.solarEnergy = render::world::buildSolarEnergyLayer(samples, 0.25);
    map.solarIrradiance = render::world::buildSolarIrradianceLayer(samples);
    const bool solarMatches = referenceVisible && readsLandingCell(camera, SolarEnergy) &&
                              readsLandingCell(flatCamera, SolarEnergy) && readsLandingCell(camera, SolarIrradiance) &&
                              readsLandingCell(flatCamera, SolarIrradiance);
    samples.back() = std::numeric_limits<double>::quiet_NaN();
    map.solarEnergy = render::world::buildSolarEnergyLayer(samples, 0.25);
    if (!solarMatches || renderFrame(camera, &map, false, std::nullopt, SolarEnergy)) {
        return false;
    }

    // Sample the equatorial seam between +X and +Z. A uniform fill isolates the stroke.
    const std::uint32_t seamCell = (grid->panelWidth - 1U) * grid->panelWidth + grid->panelWidth / 2U;
    const auto& corners = grid->cellPolygonCornerDirections[seamCell];
    const auto midpoint = world::normalizeVector(world::addVectors(corners[2], corners[3]));
    auto uniformMap = map;
    ++uniformMap.visualRevision;
    std::ranges::fill(uniformMap.cellArea.colors, glm::vec4{0.12f, 0.16f, 0.24f, 1.0f});
    const auto strokeWidth = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, &uniformMap, false)) {
            return 0;
        }
        const auto baseline = readPixel(0, 0);
        unmapPixels();
        if (!renderFrame(view, &uniformMap, true)) {
            return 0;
        }
        const auto touchesStroke = [&](int column, int row) {
            const auto pixel = readPixel(column, row);
            return std::abs(pixel[0] - baseline[0]) + std::abs(pixel[1] - baseline[1]) +
                       std::abs(pixel[2] - baseline[2]) >
                   16;
        };
        int horizontal = 0;
        int vertical = 0;
        for (int offset = -5; offset <= 5; ++offset) {
            horizontal += touchesStroke(offset, 0);
            vertical += touchesStroke(0, offset);
        }
        unmapPixels();
        return std::min(horizontal, vertical);
    };
    auto edgeCamera = camera;
    edgeCamera.orbitalAzimuthRadians = std::atan2(midpoint.coordinateZ, midpoint.coordinateX);
    edgeCamera.orbitalElevationRadians = std::asin(midpoint.coordinateY);
    const int sphereWidth = strokeWidth(edgeCamera);
    edgeCamera.orbitalDistanceUnits = 12.0f;
    const int sphereZoomedWidth = strokeWidth(edgeCamera);
    flatCamera.orbitalFlatCenterLongitudeRadians = -edgeCamera.orbitalAzimuthRadians;
    flatCamera.orbitalFlatCenterLatitudeRadians = edgeCamera.orbitalElevationRadians;
    const int flatWidth = strokeWidth(flatCamera);
    flatCamera.orbitalFlatZoom = 3.0f;
    const int flatZoomedWidth = strokeWidth(flatCamera);
    const auto stable = [](int first, int second) {
        return first > 0 && first <= 5 && second > 0 && second <= 5 && std::abs(first - second) <= 1;
    };
    const bool gridStable = stable(sphereWidth, sphereZoomedWidth) && stable(flatWidth, flatZoomedWidth);
    std::printf("[thermal-globe-grid] sphere %d/%d px, flat %d/%d px across zoom levels (%s)\n", sphereWidth,
                sphereZoomedWidth, flatWidth, flatZoomedWidth, gridStable ? "PASS" : "FAIL");
    // Check an oblique direction and the panel seam on both projections.
    flatCamera.orbitalFlatZoom = 1.f;
    const bool radialMatches = verifyHydrostaticLayers(map, [&](auto mode) {
        return readsLandingCell(camera, mode) && readsLandingCell(edgeCamera, mode) &&
               readsLandingCell(flatCamera, mode);
    });
    std::printf("[globe-hydrostatics] one color per depth on both projections (%s)\n", radialMatches ? "PASS" : "FAIL");
    return cellMatches && volumeMatches && materialMatches && gridStable && radialMatches;
}

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobeAxis(int drawableHeight, const RenderFrame& renderFrame, const ReadPixel& readPixel,
                            const UnmapPixels& unmapPixels) {
    const auto grid = buildGlobeTestGrid();
    if (!grid) {
        return false;
    }
    auto uniformMap = render::world::buildPlanetSurfaceMap(grid, 3U, 1U, 1U);
    std::ranges::fill(uniformMap.cellArea.colors, glm::vec4{0.12f, 0.16f, 0.24f, 1.0f});
    engine::camera::CameraState camera{};
    camera.orbitalElevationRadians = 0.0f;
    const auto projectHeightToRow = [drawableHeight](const engine::camera::CameraState& view, float heightAboveCenter) {
        const float depth = view.orbitalDistanceUnits - heightAboveCenter * std::sin(view.orbitalElevationRadians);
        const float up = heightAboveCenter * std::cos(view.orbitalElevationRadians);
        return static_cast<int>(
            std::lround(-0.5f * drawableHeight * up / (depth * std::tan(0.5f * view.verticalFieldOfViewRadians))));
    };
    constexpr float globeRadius = engine::globe::orbitalGlobeRenderRadius;
    constexpr float guideRadius = 1.16f * globeRadius;
    constexpr int labelOffset = 24;
    const auto readsPoleLetters = [&](const engine::camera::CameraState& view) {
        const int northLabelRow = projectHeightToRow(view, guideRadius) - labelOffset;
        const int southLabelRow = projectHeightToRow(view, -guideRadius) + labelOffset;
        const auto northLetter = readPixel(-5, northLabelRow);
        // The horizontal stroke crosses a different pixel row at each fractional projection.
        const int southLetterRed = std::max({readPixel(0, southLabelRow - 6)[0], readPixel(0, southLabelRow - 7)[0],
                                             readPixel(0, southLabelRow - 8)[0]});
        return northLetter[2] > 215 && southLetterRed > 230;
    };
    const auto measureGuide = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, &uniformMap, false)) {
            return 0;
        }
        const auto northRing = readPixel(3, projectHeightToRow(view, globeRadius));
        const auto southRing = readPixel(3, projectHeightToRow(view, -globeRadius));
        const bool poles = northRing[2] > 215 && northRing[1] > 180 && southRing[0] > 230 && readsPoleLetters(view);
        const auto background = readPixel(6, 9);
        int strokeWidth = 0;
        for (int column = -5; column <= 5; ++column) {
            const auto pixel = readPixel(column, 9);
            strokeWidth += std::abs(pixel[2] - background[2]) > 10;
        }
        unmapPixels();
        return poles ? strokeWidth : 0;
    };
    const int normalWidth = measureGuide(camera);
    auto zoomed = camera;
    zoomed.orbitalDistanceUnits = 21.0f;
    const int zoomedWidth = measureGuide(zoomed);
    auto tilted = camera;
    tilted.orbitalDistanceUnits = 65.0f;
    tilted.orbitalElevationRadians = 1.48f;
    if (!renderFrame(tilted, &uniformMap, false)) {
        return false;
    }
    const bool separatedLabels = readsPoleLetters(tilted);
    unmapPixels();
    camera.orbitalFlatMapEnabled = true;
    if (!renderFrame(camera, &uniformMap, false)) {
        return false;
    }
    const int northLabelRow = projectHeightToRow(camera, guideRadius) - labelOffset;
    const int southLabelRow = projectHeightToRow(camera, -guideRadius) + labelOffset;
    const bool flatMapClear = readPixel(0, 9) == readPixel(6, 9) &&
                              readPixel(-5, northLabelRow) == readPixel(40, northLabelRow) &&
                              readPixel(0, southLabelRow - 7) == readPixel(40, southLabelRow - 7);
    unmapPixels();
    const bool passed =
        normalWidth > 0 && normalWidth <= 4 && normalWidth == zoomedWidth && separatedLabels && flatMapClear;
    std::printf("[thermal-globe-axis] pole labels and stroke %d/%d px, labels separated=%d, flat map clear=%d (%s)\n",
                normalWidth, zoomedWidth, separatedLabels, flatMapClear, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
