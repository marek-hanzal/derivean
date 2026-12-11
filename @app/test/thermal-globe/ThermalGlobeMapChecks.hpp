#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "sphere/location/fn/LocateDelaunayCell.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::application::test {

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobeMapLayers(const engine::camera::CameraState& camera, float aspectRatio,
                                 const RenderFrame& renderFrame, const ReadPixel& readPixel,
                                 const UnmapPixels& unmapPixels) {
    using enum engine::camera::OrbitalDiagnosticOverlayMode;
    constexpr double surfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto direction = glm::normalize(engine::camera::computeActiveCameraPosition(camera));
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::coarsePostImpactSubdivisionLevel, surfaceRadiusMeters);
    auto secularState = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel}, grid);
    // Distinct geothermal flux values ensure shader switches layers cleanly instead of reusing temperature colors.
    for (std::size_t cellIndex = 0U; cellIndex < secularState.cells.size(); ++cellIndex) {
        secularState.cells[cellIndex].geothermalHeatFluxWattsPerSquareMeter =
            0.05 + 0.02 * static_cast<double>(cellIndex);
        secularState.cells[cellIndex].mantlePotentialTemperatureKelvin =
            1'500.0 + 15.0 * static_cast<double>(cellIndex);
    }
    const auto map = render::world::buildPlanetSurfaceMap(grid, secularState, ThermalState, 1U);
    const auto readsLandingCell = [&](const engine::camera::CameraState& view,
                                      engine::camera::OrbitalDiagnosticOverlayMode mode,
                                      const render::world::PlanetSurfaceMapLayer& layer) {
        const auto landing = engine::surfaceExplorer::pickSurfaceDestination(view, {0.5f, 0.5f}, aspectRatio);
        if (!landing || !renderFrame(view, 100.0f, &map, false, std::nullopt, mode)) {
            return false;
        }
        const auto cell = simulation::sphere::locateVoronoiCell(*grid, {landing->x, landing->y, landing->z});
        const auto expected = layer.colors[cell] * 255.0f;
        const auto pixel = readPixel(0, 0);
        unmapPixels();
        return std::abs(pixel[0] - expected.r) < 2.0f && std::abs(pixel[1] - expected.g) < 2.0f &&
               std::abs(pixel[2] - expected.b) < 2.0f;
    };
    auto flatCamera = camera;
    flatCamera.orbitalFlatMapEnabled = true;
    flatCamera.orbitalFlatCenterLongitudeRadians = std::atan2(-direction.z, direction.x);
    flatCamera.orbitalFlatCenterLatitudeRadians = std::asin(direction.y);
    const bool temperatureMatches = readsLandingCell(camera, ThermalState, map.temperature) &&
                                    readsLandingCell(flatCamera, ThermalState, map.temperature);
    const bool fluxMatches = readsLandingCell(camera, GeothermalHeatFlux, map.geothermalHeatFlux) &&
                             readsLandingCell(flatCamera, GeothermalHeatFlux, map.geothermalHeatFlux);
    const bool mantleMatches = readsLandingCell(camera, MantlePotentialTemperature, map.mantlePotentialTemperature) &&
                               readsLandingCell(flatCamera, MantlePotentialTemperature, map.mantlePotentialTemperature);
    const bool cellMatches = temperatureMatches && fluxMatches && mantleMatches;
    std::printf("[thermal-globe-legend] CPU cell matches sphere and flat map (temperature=%d flux=%d mantle=%d): %s\n",
                temperatureMatches, fluxMatches, mantleMatches, cellMatches ? "PASS" : "FAIL");

    // Center both projections on a real cell edge. A uniform fill isolates the stroke from temperature contrast.
    const auto& edges = grid->edges;
    const auto& midpoint = std::ranges::min_element(edges, {}, [](const auto& edge) {
                               return std::abs(edge.midpointDirection.coordinateY);
                           })->midpointDirection;
    auto uniformState = secularState;
    for (auto& cell : uniformState.cells) {
        cell.surfaceTemperatureKelvin = 100.0;
    }
    const auto uniformMap = render::world::buildPlanetSurfaceMap(grid, uniformState, ThermalState, 2U);
    const auto strokeWidth = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, 100.0f, &uniformMap, false)) {
            return 0;
        }
        const auto baseline = readPixel(0, 0);
        unmapPixels();
        if (!renderFrame(view, 100.0f, &uniformMap, true)) {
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
    return cellMatches && gridStable;
}

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobeAxis(int drawableHeight, const RenderFrame& renderFrame, const ReadPixel& readPixel,
                            const UnmapPixels& unmapPixels) {
    constexpr double surfaceRadiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;
    const auto grid = simulation::sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        simulation::sphere::coarsePostImpactSubdivisionLevel, surfaceRadiusMeters);
    auto uniformState = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel}, grid);
    for (auto& cell : uniformState.cells) {
        cell.surfaceTemperatureKelvin = 100.0;
    }
    const auto uniformMap = render::world::buildPlanetSurfaceMap(
        grid, uniformState, engine::camera::OrbitalDiagnosticOverlayMode::ThermalState, 3U);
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
        if (!renderFrame(view, 100.0f, &uniformMap, false)) {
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
    if (!renderFrame(tilted, 100.0f, &uniformMap, false)) {
        return false;
    }
    const bool separatedLabels = readsPoleLetters(tilted);
    unmapPixels();
    camera.orbitalFlatMapEnabled = true;
    if (!renderFrame(camera, 100.0f, &uniformMap, false)) {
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
