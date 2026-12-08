#include "OrbitalPlayerArrowContractTests.hpp"

#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

bool verifyOrbitalPlayerArrow(
    engine::world::SimulationWorldState& worldState,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    const std::function<bool(std::vector<std::uint8_t>&)>& capture
) {
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    constexpr int headingPixels = 9;
    constexpr int visibleColorDifference = 85;
    constexpr int unchangedColorDifference = 8;
    const auto setAnchor = [&](double longitudeDegrees) {
        worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            worldState.planetGrid, simulation::sphere::computeDirectionFromGeographicDegrees(0.0, longitudeDegrees)
        );
        worldState.cameraState.surfacePositionMeters.x = 0.0f;
        worldState.cameraState.surfacePositionMeters.z = 0.0f;
    };

    auto& camera = worldState.cameraState;
    camera.orbitalFlatMapEnabled = true;
    camera.orbitalFlatCenterLatRadians = 0.0f;
    camera.orbitalFlatZoom = 8.0f;
    camera.orbitalFlatCenterLonRadians = static_cast<float>(179.80 * radiansPerDegree);
    camera.surfacePitchRadians = 1.56f;
    camera.surfaceYawRadians = static_cast<float>(std::numbers::pi / 2.0);
    camera.isWalkModeEnabled = false;
    const auto pixelCount = static_cast<std::size_t>(imageWidth) * imageHeight;
    std::vector<std::uint8_t> reference(pixelCount * 4U);
    std::vector<std::uint8_t> image(pixelCount * 4U);
    const auto colorDifference = [&](int column, int row) {
        const auto offset = (static_cast<std::size_t>(row) * imageWidth + static_cast<unsigned>(column)) * 4U;
        return std::abs(image[offset] - reference[offset]) + std::abs(image[offset + 1U] - reference[offset + 1U]) +
            std::abs(image[offset + 2U] - reference[offset + 2U]);
    };
    const auto verifyHeading = [&](const char* description, int column, int row, int headingEast, int headingDown) {
        if (!capture(image)) {
            return false;
        }
        const int center = colorDifference(column, row);
        const int ahead = colorDifference(column + headingEast, row + headingDown);
        const int behind = colorDifference(column - headingEast, row - headingDown);
        const bool passed = center >= visibleColorDifference && ahead >= visibleColorDifference &&
            behind <= unchangedColorDifference;
        std::printf(
            "[test-gpu] #247 %s: marker color difference center=%d ahead=%d behind=%d (%s)\n",
            description, center, ahead, behind, passed ? "PASS" : "FAIL"
        );
        return passed;
    };

    setAnchor(150.0);
    if (!capture(reference)) {
        return false;
    }
    // A controlled pre-reanchor offset puts the marker more than one glyph from its old anchor at this zoom.
    // On the equator the expected eastward angle is the horizontal arc divided by the planet radius.
    constexpr float offsetEastMeters = 60000.0f;
    setAnchor(179.80);
    camera.surfacePositionMeters.x = offsetEastMeters;
    const auto scale = engine::globe::computeOrbitalFlatMapScale(
        static_cast<float>(imageWidth) / static_cast<float>(imageHeight), camera.orbitalFlatZoom
    );
    const auto centerRow = static_cast<int>(imageHeight / 2U);
    const auto centerColumn = static_cast<int>(imageWidth / 2U);
    const int playerColumn = centerColumn + static_cast<int>(std::round(
        scale.x * offsetEastMeters / worldState.planetGrid.planetRadiusMeters * imageWidth / (2.0 * std::numbers::pi)
    ));
    bool passed = verifyHeading("flat fly heading across the date line", playerColumn, centerRow, headingPixels, 0);
    passed &= colorDifference(centerColumn, centerRow) <= unchangedColorDifference;
    engine::world::moveSurfaceCameraAndReanchor(worldState, 0.0f, 0.0f, 0.0f);
    passed &= std::abs(camera.surfacePositionMeters.x) < 0.125f;
    passed &= verifyHeading("flat after reanchor", playerColumn, centerRow, headingPixels, 0);
    camera.orbitalAzimuthRadians = -2.0f;
    camera.orbitalElevationRadians = -0.5f;
    camera.surfacePitchRadians = -1.56f;
    passed &= verifyHeading("flat after orbit turn", playerColumn, centerRow, headingPixels, 0);
    camera.isWalkModeEnabled = true;
    camera.surfaceYawRadians = 0.0f;
    passed &= verifyHeading("flat walk after surface turn", playerColumn, centerRow, 0, -headingPixels);

    struct PolarView {
        int hemisphere;
        double yawRadians;
        double departureLongitudeDegrees;
        double mapCenterDegrees;
    };
    constexpr std::array polarViews{
        PolarView{1, std::numbers::pi / 2.0, 180.0, 170.0},
        PolarView{1, 0.0, -90.0, 170.0},
        PolarView{-1, -std::numbers::pi / 4.0, -135.0, -95.0},
        PolarView{-1, std::numbers::pi / 2.0, 0.0, -95.0},
    };
    camera.orbitalFlatZoom = 1.0f;
    camera.orbitalFlatCenterLatRadians = 0.0f;
    const auto polarMapScale = engine::globe::computeOrbitalFlatMapScale(
        static_cast<float>(imageWidth) / static_cast<float>(imageHeight), camera.orbitalFlatZoom
    );
    for (const auto& view : polarViews) {
        camera.orbitalFlatCenterLonRadians = static_cast<float>(view.mapCenterDegrees * radiansPerDegree);
        camera.surfaceYawRadians = static_cast<float>(view.yawRadians);
        setAnchor(40.0);
        if (!capture(reference)) {
            return false;
        }
        worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            worldState.planetGrid, {0.0, static_cast<double>(view.hemisphere), 0.0}
        );
        if (!capture(image)) {
            return false;
        }
        // The known yaw at each pole gives a distinct departing meridian. The rear shoulders
        // lie just inside the map edge and the arrow tip points farther along that meridian.
        const double longitudeOffsetDegrees = std::remainder(
            view.departureLongitudeDegrees - view.mapCenterDegrees, 360.0
        );
        const int column = centerColumn + static_cast<int>(std::lround(
            polarMapScale.x * longitudeOffsetDegrees * imageWidth / 360.0
        ));
        const double edgeRow = (1.0 - view.hemisphere * polarMapScale.y) * imageHeight * 0.5;
        const auto rowAt = [&](int inwardPixels) {
            return static_cast<int>(std::floor(edgeRow + view.hemisphere * inwardPixels));
        };
        const int leftShoulder = colorDifference(column - 8, rowAt(4));
        const int rightShoulder = colorDifference(column + 8, rowAt(4));
        const int body = colorDifference(column, rowAt(14));
        const int tip = colorDifference(column, rowAt(29));
        const int besideTip = colorDifference(column + 8, rowAt(29));
        const int notch = colorDifference(column, rowAt(5));
        int visibleRows = 0;
        for (int inwardPixels = 0; inwardPixels <= 35; ++inwardPixels) {
            bool rowIsVisible = false;
            for (int across = -13; across <= 13; ++across) {
                rowIsVisible |= colorDifference(column + across, rowAt(inwardPixels)) >= visibleColorDifference;
            }
            visibleRows += rowIsVisible ? 1 : 0;
        }
        // The compass silhouette spans 29 logical pixels before subpixel filtering.
        constexpr int minimumVisibleHeightPixels = 27;
        const bool polarVisible = leftShoulder >= visibleColorDifference && rightShoulder >= visibleColorDifference &&
            body >= visibleColorDifference && tip >= visibleColorDifference && besideTip <= unchangedColorDifference &&
            notch <= unchangedColorDifference && visibleRows >= minimumVisibleHeightPixels;
        std::printf(
            "[test-gpu] #304 %s pole at %.0f degrees: shoulders=%d/%d body=%d tip=%d beside=%d notch=%d height=%d (%s)\n",
            view.hemisphere > 0 ? "north" : "south", view.departureLongitudeDegrees, leftShoulder, rightShoulder,
            body, tip, besideTip, notch, visibleRows, polarVisible ? "PASS" : "FAIL"
        );
        passed &= polarVisible;
    }

    camera.orbitalFlatMapEnabled = false;
    camera.orbitalAzimuthRadians = 0.0f;
    camera.orbitalElevationRadians = 0.0f;
    camera.surfaceYawRadians = static_cast<float>(std::numbers::pi / 2.0);
    for (const float distance : {26.0f, 45.0f}) {
        camera.orbitalDistanceUnits = distance;
        setAnchor(180.0);
        if (!capture(reference)) {
            return false;
        }
        setAnchor(145.0);
        if (!capture(image) || image != reference) {
            std::fprintf(stderr, "[test-gpu] #247 marker must stay behind the globe\n");
            passed = false;
        }
        // The radius is 10 globe units, with up to 0.22 units of negative relief. This point is
        // just past even that smaller sphere's perspective limb and a few pixels from the silhouette.
        constexpr double minimumGlobeRadius = 9.78;
        const double farSideOfLimbDegrees = std::acos(minimumGlobeRadius / distance) / radiansPerDegree + 1.0;
        setAnchor(farSideOfLimbDegrees);
        if (!capture(image) || image != reference) {
            std::fprintf(stderr, "[test-gpu] #247 marker leaked around the perspective limb at %.2f degrees\n",
                farSideOfLimbDegrees);
            passed = false;
        }
        setAnchor(0.0);
        passed &= verifyHeading("visible globe bearing at fixed pixel size", centerColumn, centerRow, headingPixels, 0);
    }
    return passed;
}

} // namespace derivean::application::test
