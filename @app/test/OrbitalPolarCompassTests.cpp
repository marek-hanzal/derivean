#include "OrbitalPolarCompassTests.hpp"

#include "OrbitalFrameCapture.hpp"

#include "globe/fn/RaycastPlanetGlobe.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_error.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double radiansPerDegree = std::numbers::pi / 180.0;
constexpr int differenceThreshold = 24;

struct CompassMask {
    std::vector<bool> coverage;
    int side;
    int firstColumn;
    int lastColumn;
    int firstRow;
    int lastRow;
    int coveredPixels;
};

CompassMask findCompassMask(
    const std::vector<std::uint8_t>& image,
    const std::vector<std::uint8_t>& background,
    int width,
    int centerRow,
    int radius
) {
    const int side = 2 * radius + 1;
    CompassMask mask{std::vector<bool>(side * side), side, side, -1, side, -1, 0};
    for (int row = 0; row < side; ++row) {
        for (int column = 0; column < side; ++column) {
            const auto offset = (static_cast<std::size_t>(centerRow - radius + row) * width +
                width / 2 - radius + column) * 4U;
            const int difference = std::abs(image[offset] - background[offset]) +
                std::abs(image[offset + 1U] - background[offset + 1U]) +
                std::abs(image[offset + 2U] - background[offset + 2U]);
            if (difference >= differenceThreshold) {
                mask.coverage[row * side + column] = true;
                mask.firstColumn = std::min(mask.firstColumn, column);
                mask.lastColumn = std::max(mask.lastColumn, column);
                mask.firstRow = std::min(mask.firstRow, row);
                mask.lastRow = std::max(mask.lastRow, row);
                ++mask.coveredPixels;
            }
        }
    }
    return mask;
}

int countOverlappingPixels(const CompassMask& control, const CompassMask& polar, int columnOffset, int rowOffset) {
    int overlappingPixels = 0;
    for (int row = control.firstRow; row <= control.lastRow; ++row) {
        for (int column = control.firstColumn; column <= control.lastColumn; ++column) {
            const int polarRow = row + rowOffset;
            const int polarColumn = column + columnOffset;
            if (polarRow >= 0 && polarRow < polar.side && polarColumn >= 0 && polarColumn < polar.side &&
                control.coverage[row * control.side + column] && polar.coverage[polarRow * polar.side + polarColumn]) {
                ++overlappingPixels;
            }
        }
    }
    return overlappingPixels;
}

double alignedSilhouetteOverlap(const CompassMask& control, const CompassMask& polar) {
    const int columnOffset = (polar.firstColumn + polar.lastColumn - control.firstColumn - control.lastColumn) / 2;
    const int rowOffset = (polar.firstRow + polar.lastRow - control.firstRow - control.lastRow) / 2;
    int bestOverlap = 0;
    // The control and the polar marker can land on different fractions of a drawable pixel.
    for (const int verticalAdjustment : {-1, 0, 1}) {
        for (const int horizontalAdjustment : {-1, 0, 1}) {
            bestOverlap = std::max(bestOverlap, countOverlappingPixels(
                control, polar, columnOffset + horizontalAdjustment, rowOffset + verticalAdjustment
            ));
        }
    }
    return static_cast<double>(bestOverlap) / std::max(1, control.coveredPixels + polar.coveredPixels - bestOverlap);
}

} // namespace

bool verifyPolarCompassSilhouettes(
    const OrbitalFrameCapture& frame,
    const render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulation,
    engine::world::SimulationWorldState& world,
    int width,
    int height,
    int pixelScale
) {
    struct PolarView {
        double latitude;
        int headingEast;
        int headingNorth;
        float zoom;
        bool atEdge;
    };
    constexpr std::array views{
        PolarView{89.95, 0, 1, 1.0f, true},
        PolarView{89.95, 0, -1, 1.0f, true},
        PolarView{-89.95, 0, -1, 1.0f, true},
        PolarView{-89.95, 0, 1, 1.0f, true},
        PolarView{89.75, 1, 1, 4.0f, true},
        PolarView{-89.6, -1, 1, 2.0f, true},
        PolarView{89.95, -1, 0, 8.0f, true},
        PolarView{85.4, 0, 1, 1.0f, true},
        PolarView{85.4, 0, -1, 1.0f, false},
        PolarView{80.0, 0, 1, 1.0f, false},
        PolarView{-88.0, 1, -1, 8.0f, false},
    };
    const int radius = 36 * pixelScale;
    const glm::vec3 sunlight{1.0f, 0.0f, 0.0f};
    const auto setAnchor = [&](double latitude, double longitude) {
        world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            world.planetGrid, derivean::simulation::sphere::computeDirectionFromGeographicDegrees(latitude, longitude)
        );
    };
    auto& camera = world.cameraState;
    camera.orbitalFlatMapEnabled = true;
    camera.orbitalFlatCenterLonRadians = 0.0f;
    camera.orbitalDiagnosticOverlayMode = engine::camera::OrbitalDiagnosticOverlayMode::ThermalState;
    std::vector<std::uint8_t> image;
    std::vector<std::uint8_t> background;
    const auto captureMask = [&](double latitude, float centerLatitudeRadians, int centerRow, const PolarView& view) {
        camera.orbitalFlatCenterLatRadians = centerLatitudeRadians;
        // Equirectangular longitude stretches by 1/cos(latitude). Set the local yaw to give the
        // pole and equator the same chart bearing, including diagonals near the longitude singularity.
        camera.surfaceYawRadians = static_cast<float>(std::atan2(
            view.headingEast * std::cos(latitude * radiansPerDegree), view.headingNorth
        ));
        setAnchor(0.0, 180.0);
        if (!frame.capture(renderer, simulation, world, sunlight, static_cast<float>(pixelScale), background)) {
            return CompassMask{};
        }
        setAnchor(latitude, 0.0);
        if (!frame.capture(renderer, simulation, world, sunlight, static_cast<float>(pixelScale), image)) {
            return CompassMask{};
        }
        return findCompassMask(image, background, width, centerRow, radius);
    };

    bool passed = true;
    for (const auto& view : views) {
        const double hemisphere = view.latitude > 0.0 ? 1.0 : -1.0;
        camera.orbitalFlatZoom = view.zoom;
        const double mapScale = engine::globe::computeOrbitalFlatMapScale(static_cast<float>(width) / height, view.zoom).y;
        // Put the pole safely inside the framebuffer at high zoom so only the geographic edge clips.
        const float centerLatitude = view.zoom == 1.0f ? 0.0f : static_cast<float>(
            hemisphere * (std::numbers::pi / 2.0) * (1.0 - 0.85 / mapScale)
        );
        const auto screenRow = [&](double latitudeDegrees) {
            return height * (1.0 - mapScale * (latitudeDegrees * radiansPerDegree - centerLatitude) /
                (std::numbers::pi / 2.0)) / 2.0;
        };
        const int centerRow = static_cast<int>(std::lround(screenRow(view.latitude)));
        const auto control = captureMask(0.0, 0.0f, height / 2, view);
        const auto polar = captureMask(view.latitude, centerLatitude, centerRow, view);
        if (control.coverage.empty() || polar.coverage.empty()) {
            std::fprintf(stderr, "[test-gpu] #322 compass frame capture: %s\n", SDL_GetError());
            return false;
        }
        const double overlap = alignedSilhouetteOverlap(control, polar);
        const double poleRow = screenRow(hemisphere * 90.0);
        const double edgeClearance = (hemisphere * (centerRow - radius +
            (hemisphere > 0 ? polar.firstRow : polar.lastRow) + 0.5 - poleRow)) / pixelScale;
        const bool positioned = view.atEdge
            ? edgeClearance >= -0.5 && edgeClearance <= 3.0
            : std::abs(polar.firstRow - control.firstRow) <= pixelScale;
        const bool valid = overlap >= 0.86 && positioned;
        std::printf(
            "[test-gpu] #322 latitude %.2f bearing (%d east, %d north), zoom %.0f %dx: "
            "silhouette overlap %.3f, edge clearance %.2f logical pixels (%s)\n",
            view.latitude, view.headingEast, view.headingNorth, view.zoom, pixelScale,
            overlap, edgeClearance, valid ? "PASS" : "FAIL"
        );
        passed &= valid;
    }
    camera.orbitalFlatCenterLatRadians = 0.0f;
    return passed;
}

} // namespace derivean::application::test
