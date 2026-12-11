#pragma once

#include "camera/schema/CameraState.hpp"
#include "globe/constant/OrbitalGlobeRenderRadius.hpp"
#include "surface-location-marker/schema/SurfaceLocationMarker.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

template <typename RenderFrame, typename ReadPixel, typename UnmapPixels>
bool verifyThermalGlobePlayerMarker(int drawableHeight, const RenderFrame& renderFrame, const ReadPixel& readPixel,
                                    const UnmapPixels& unmapPixels) {
    engine::camera::CameraState camera{};
    camera.orbitalAzimuthRadians = 0.0f;
    camera.orbitalElevationRadians = 0.0f;
    using render::world::SurfaceLocationMarker;
    const SurfaceLocationMarker northward{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}};
    const auto isRed = [](const auto& pixel) {
        return pixel[0] > 170 && pixel[1] < 75 && pixel[2] < 90;
    };
    const auto isBlack = [](const auto& pixel) {
        return std::ranges::max(pixel) < 45;
    };
    const auto centeredOnPlayer = [&] {
        int coveredPixels = 0;
        double horizontalSum = 0.0;
        double verticalSum = 0.0;
        for (int row = -55; row <= 55; ++row) {
            for (int column = -55; column <= 55; ++column) {
                const auto pixel = readPixel(column, row);
                if (!isRed(pixel) && !isBlack(pixel)) {
                    continue;
                }
                ++coveredPixels;
                horizontalSum += column + 0.5;
                verticalSum += row + 0.5;
            }
        }
        return coveredPixels > 0 && std::abs(horizontalSum) <= 2.0 * coveredPixels &&
               std::abs(verticalSum) <= 2.0 * coveredPixels;
    };
    const auto redHeight = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, 4000.0f, nullptr, false, northward)) {
            return 0;
        }
        int height = 0;
        for (int row = -52; row < 48; ++row) {
            for (int column = 1; column < 40; ++column) {
                if (isRed(readPixel(column, row))) {
                    height = row + 52;
                }
            }
        }
        unmapPixels();
        return height;
    };
    if (!renderFrame(camera, 4000.0f)) {
        return false;
    }
    const auto uncoveredNotch = readPixel(0, 26);
    unmapPixels();
    if (!renderFrame(camera, 4000.0f, nullptr, false, northward)) {
        return false;
    }
    const bool shape = isRed(readPixel(10, 0)) && isBlack(readPixel(-10, 0)) && isBlack(readPixel(18, 0)) &&
                       readPixel(0, 26) == uncoveredNotch && isRed(readPixel(23, 22));
    const bool northCentered = centeredOnPlayer();
    unmapPixels();

    const int normalSphere = redHeight(camera);
    auto sphereView = camera;
    sphereView.orbitalDistanceUnits = engine::globe::orbitalGlobeRenderRadius + 2.0f;
    const int nearSphere = redHeight(sphereView);
    sphereView.orbitalDistanceUnits = 65.0f;
    const int farSphere = redHeight(sphereView);

    const SurfaceLocationMarker eastward{northward.surfaceDirection, {0.0, 0.0, -1.0}};
    const auto followsEastwardHeading = [&](const engine::camera::CameraState& view) {
        if (!renderFrame(view, 4000.0f, nullptr, false, eastward)) {
            return false;
        }
        const bool turned = isRed(readPixel(4, 12)) && isBlack(readPixel(14, -4)) && centeredOnPlayer();
        unmapPixels();
        return turned;
    };
    const bool globeTurns = followsEastwardHeading(camera);

    const auto redWidth = [&](const SurfaceLocationMarker& marker, int centerColumn) {
        if (!renderFrame(camera, 4000.0f, nullptr, false, marker)) {
            return -1;
        }
        int width = 0;
        for (int column = centerColumn - 45; column <= centerColumn + 45; ++column) {
            width += isRed(readPixel(column, 3));
        }
        unmapPixels();
        return width;
    };
    constexpr double obliqueEast = 0.78;
    const SurfaceLocationMarker oblique{{std::sqrt(1.0 - obliqueEast * obliqueEast), 0.0, -obliqueEast},
                                        northward.tangentHeading};
    constexpr float globeRadius = engine::globe::orbitalGlobeRenderRadius;
    const double obliqueDepth = camera.orbitalDistanceUnits - globeRadius * oblique.surfaceDirection.x;
    const int obliqueColumn =
        static_cast<int>(std::lround(0.5 * drawableHeight * globeRadius * -oblique.surfaceDirection.z /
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
    const bool passed = shape && northCentered && normalSphere >= 77 && normalSphere <= 81 && sameHeight(nearSphere) &&
                        sameHeight(farSphere) && sameHeight(normalMap) && sameHeight(zoomedMap) && globeTurns &&
                        flatMapTurns && foreshortened && farSideHidden;
    std::printf(
        "[thermal-globe-marker] shape=%d, center=%d, size globe %d/%d/%d px, flat %d/%d px, centered turns=%d/%d, "
        "face width %d/%d px (front/oblique), far side hidden=%d (%s)\n",
        shape, northCentered, farSphere, normalSphere, nearSphere, normalMap, zoomedMap, globeTurns, flatMapTurns,
        frontWidth, obliqueWidth, farSideHidden, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
