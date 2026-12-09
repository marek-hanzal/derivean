#pragma once

#include "camera/fn/CameraOperations.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "planet-temperature-map/fn/BuildPlanetTemperatureMap.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>

namespace derivean::application::test {

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobeMapLayers(const engine::camera::CameraState& camera, float aspectRatio,
    const RenderFrame& renderFrame, const ReadPixel& readPixel, const UnmapPixels& unmapPixels) {
    using namespace simulation::postImpact;
    const auto direction = glm::normalize(engine::camera::computeActiveCameraPosition(camera));
    const auto regionalCooling = evaluatePostImpactPlanetCooling(0.0);
    if (!regionalCooling) return false;
    const auto map = render::world::buildPlanetTemperatureMap(*regionalCooling);
    const auto readsLandingRegion = [&](const engine::camera::CameraState& view) {
        const auto landing = engine::surfaceExplorer::pickSurfaceDestination(view, {0.5f, 0.5f}, aspectRatio);
        if (!landing || !renderFrame(view, 100.0f, &map, false)) return false;
        const auto region = locatePostImpactPlanetRegion({landing->x, landing->y, landing->z});
        const auto expected = map.temperatureColors[region] * 255.0f;
        const auto pixel = readPixel(0, 0);
        unmapPixels();
        return std::abs(pixel[0] - expected.r) < 2.0f && std::abs(pixel[1] - expected.g) < 2.0f &&
            std::abs(pixel[2] - expected.b) < 2.0f;
    };
    auto flatCamera = camera;
    flatCamera.orbitalFlatMapEnabled = true;
    flatCamera.orbitalFlatCenterLonRadians = std::atan2(-direction.z, direction.x);
    flatCamera.orbitalFlatCenterLatRadians = std::asin(direction.y);
    const bool regionMatches = readsLandingRegion(camera) && readsLandingRegion(flatCamera);
    std::printf("[thermal-globe-legend] CPU region matches sphere and flat temperature layer: %s\n", regionMatches ? "PASS" : "FAIL");

    // Center both projections on a real cell edge. A uniform fill isolates the stroke from temperature contrast.
    const auto& edges = postImpactPlanetGrid().edges;
    const auto& midpoint = std::ranges::min_element(edges, {}, [](const auto& edge) {
        return std::abs(edge.midpointDirection.coordinateY);
    })->midpointDirection;
    PostImpactPlanetCooling uniformCooling{};
    uniformCooling.surfaceTemperaturesKelvin.fill(100.0);
    const auto uniformMap = render::world::buildPlanetTemperatureMap(uniformCooling);
    const auto strokeWidth = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, 100.0f, &uniformMap, false)) return 0;
        const auto baseline = readPixel(0, 0);
        unmapPixels();
        if (!renderFrame(view, 100.0f, &uniformMap, true)) return 0;
        const auto touchesStroke = [&](int column, int row) {
            const auto pixel = readPixel(column, row);
            return std::abs(pixel[0] - baseline[0]) + std::abs(pixel[1] - baseline[1]) +
                std::abs(pixel[2] - baseline[2]) > 16;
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
    flatCamera.orbitalFlatCenterLonRadians = -edgeCamera.orbitalAzimuthRadians;
    flatCamera.orbitalFlatCenterLatRadians = edgeCamera.orbitalElevationRadians;
    const int flatWidth = strokeWidth(flatCamera);
    flatCamera.orbitalFlatZoom = 3.0f;
    const int flatZoomedWidth = strokeWidth(flatCamera);
    const auto stable = [](int first, int second) {
        return first > 0 && first <= 5 && second > 0 && second <= 5 && std::abs(first - second) <= 1;
    };
    const bool grid = stable(sphereWidth, sphereZoomedWidth) && stable(flatWidth, flatZoomedWidth);
    std::printf("[thermal-globe-grid] sphere %d/%d px, flat %d/%d px across zoom levels (%s)\n",
        sphereWidth, sphereZoomedWidth, flatWidth, flatZoomedWidth, grid ? "PASS" : "FAIL");
    return regionMatches && grid;
}

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobeAxis(int drawableHeight, const RenderFrame& renderFrame, const ReadPixel& readPixel,
    const UnmapPixels& unmapPixels) {
    simulation::postImpact::PostImpactPlanetCooling uniformCooling{};
    uniformCooling.surfaceTemperaturesKelvin.fill(100.0);
    const auto uniformMap = render::world::buildPlanetTemperatureMap(uniformCooling);
    engine::camera::CameraState camera{};
    camera.orbitalElevationRadians = 0.0f;
    const auto projectHeightToRow = [drawableHeight](const engine::camera::CameraState& view, float heightAboveCenter) {
        const float depth = view.orbitalDistanceUnits - heightAboveCenter * std::sin(view.orbitalElevationRadians);
        const float up = heightAboveCenter * std::cos(view.orbitalElevationRadians);
        return static_cast<int>(std::lround(-0.5f * drawableHeight * up /
            (depth * std::tan(0.5f * view.verticalFieldOfViewRadians))));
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
        if (!renderFrame(view, 100.0f, &uniformMap, false)) return 0;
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
    if (!renderFrame(tilted, 100.0f, &uniformMap, false)) return false;
    const bool separatedLabels = readsPoleLetters(tilted);
    unmapPixels();
    camera.orbitalFlatMapEnabled = true;
    if (!renderFrame(camera, 100.0f, &uniformMap, false)) return false;
    const int northLabelRow = projectHeightToRow(camera, guideRadius) - labelOffset;
    const int southLabelRow = projectHeightToRow(camera, -guideRadius) + labelOffset;
    const bool flatMapClear = readPixel(0, 9) == readPixel(6, 9) &&
        readPixel(-5, northLabelRow) == readPixel(40, northLabelRow) &&
        readPixel(0, southLabelRow - 7) == readPixel(40, southLabelRow - 7);
    unmapPixels();
    const bool passed = normalWidth > 0 && normalWidth <= 4 && normalWidth == zoomedWidth && separatedLabels && flatMapClear;
    std::printf("[thermal-globe-axis] pole labels and stroke %d/%d px, labels separated=%d, flat map clear=%d (%s)\n",
        normalWidth, zoomedWidth, separatedLabels, flatMapClear, passed ? "PASS" : "FAIL");
    return passed;
}

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobePlayerMarker(int drawableHeight, const RenderFrame& renderFrame, const ReadPixel& readPixel,
    const UnmapPixels& unmapPixels) {
    engine::camera::CameraState camera{};
    camera.orbitalAzimuthRadians = 0.0f;
    camera.orbitalElevationRadians = 0.0f;
    using render::world::SurfaceLocationMarker;
    const SurfaceLocationMarker northward{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    const auto isRed = [](const auto& pixel) { return pixel[0] > 170 && pixel[1] < 75 && pixel[2] < 90; };
    const auto isBlack = [](const auto& pixel) { return std::ranges::max(pixel) < 45; };
    const auto redHeight = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, 4000.0f, nullptr, false, northward)) return 0;
        int height = 0;
        for (int row = 1; row < 100; ++row) {
            for (int column = 1; column < 40; ++column) {
                if (isRed(readPixel(column, row))) height = row;
            }
        }
        unmapPixels();
        return height;
    };
    if (!renderFrame(camera, 4000.0f)) return false;
    const auto uncoveredNotch = readPixel(0, 78);
    unmapPixels();
    if (!renderFrame(camera, 4000.0f, nullptr, false, northward)) return false;
    const bool shape = isRed(readPixel(10, 52)) && isBlack(readPixel(-10, 52)) && isBlack(readPixel(18, 52)) &&
        readPixel(0, 78) == uncoveredNotch && isRed(readPixel(23, 74));
    unmapPixels();

    const int normalSphere = redHeight(camera);
    auto sphereView = camera;
    sphereView.orbitalDistanceUnits = engine::globe::orbitalGlobeRenderRadius + 2.0f;
    const int nearSphere = redHeight(sphereView);
    sphereView.orbitalDistanceUnits = 65.0f;
    const int farSphere = redHeight(sphereView);

    const SurfaceLocationMarker eastward{northward.surfaceDirection, {0.0, 0.0, -1.0}};
    const auto followsEastwardHeading = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, 4000.0f, nullptr, false, eastward)) return false;
        const bool turned = isRed(readPixel(-52, 10)) && !isRed(readPixel(10, 52));
        unmapPixels();
        return turned;
    };
    const bool globeTurns = followsEastwardHeading(camera);

    const auto redWidth = [&](const SurfaceLocationMarker& marker, int centerColumn) {
        if (!renderFrame(camera, 4000.0f, nullptr, false, marker)) return -1;
        int width = 0;
        for (int column = centerColumn - 45; column <= centerColumn + 45; ++column) {
            width += isRed(readPixel(column, 55));
        }
        unmapPixels();
        return width;
    };
    constexpr double obliqueEast = 0.78;
    const SurfaceLocationMarker oblique{{std::sqrt(1.0 - obliqueEast * obliqueEast), 0.0, -obliqueEast}, northward.tangentHeading};
    constexpr float globeRadius = engine::globe::orbitalGlobeRenderRadius;
    const double obliqueDepth = camera.orbitalDistanceUnits - globeRadius * oblique.surfaceDirection.x;
    const int obliqueColumn = static_cast<int>(std::lround(0.5 * drawableHeight * globeRadius * -oblique.surfaceDirection.z /
        (obliqueDepth * std::tan(0.5 * camera.verticalFieldOfViewRadians))));
    const int frontWidth = redWidth(northward, 0);
    const int obliqueWidth = redWidth(oblique, obliqueColumn);
    const bool foreshortened = obliqueWidth > 0 && obliqueWidth * 2 < frontWidth;
    const bool farSideHidden = redWidth({-northward.surfaceDirection, northward.tangentHeading}, 0) == 0;

    camera.orbitalFlatMapEnabled = true;
    const bool flatMapTurns = followsEastwardHeading(camera);
    const int normalMap = redHeight(camera);
    camera.orbitalFlatZoom = 8.0f;
    const int zoomedMap = redHeight(camera);
    const auto sameHeight = [normalSphere](int height) {
        return std::abs(height - normalSphere) <= 1;
    };
    // The red face stops short of the 92-pixel silhouette because of the thick outline at the rear corner.
    const bool passed = shape && normalSphere >= 77 && normalSphere <= 81 && sameHeight(nearSphere) &&
        sameHeight(farSphere) && sameHeight(normalMap) && sameHeight(zoomedMap) && globeTurns && flatMapTurns &&
        foreshortened && farSideHidden;
    std::printf("[thermal-globe-marker] shape=%d, size globe %d/%d/%d px, flat %d/%d px, turns=%d/%d, "
        "face width %d/%d px (front/oblique), far side hidden=%d (%s)\n",
        shape, farSphere, normalSphere, nearSphere, normalMap, zoomedMap, globeTurns, flatMapTurns, frontWidth, obliqueWidth,
        farSideHidden, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
