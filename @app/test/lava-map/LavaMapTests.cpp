#include "GpuContractTests.hpp"
#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "lava-map/LavaMapFixture.hpp"
#include "lava-map/fn/LavaMap.hpp"
#include "thermal-globe/MotionMapReadback.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
using Color = std::array<int, 3>;

bool checkSite(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels,
               const engine::camera::CameraState& camera, world::Vector3Double direction, Color expected, bool ring) {
    const auto projected = engine::globe::projectOrbitalMapPoint(
        camera, motionMap::aspect, {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    if (!projected) {
        return false;
    }
    const auto horizontal = projected->x * motionMap::width;
    const auto vertical = projected->y * motionMap::height;
    if (horizontal < 9 || vertical < 9 || horizontal >= motionMap::width - 9 || vertical >= motionMap::height - 9) {
        return false;
    }
    int brightPixels = 0;
    for (int row = int(vertical) - 8; row <= int(vertical) + 8; ++row) {
        for (int column = int(horizontal) - 8; column <= int(horizontal) + 8; ++column) {
            const auto color = target.readRgb(pixels, column, row);
            const double radius = std::hypot(column + 0.5 - horizontal, row + 0.5 - vertical);
            // The ring sits at five pixels at this resolution. Allow the antialiased edge.
            if (ring && radius >= 3 && radius <= 7) {
                brightPixels += *std::ranges::min_element(color) >= 190;
            } else if (!std::ranges::equal(color, expected, [](int actual, int wanted) {
                           return std::abs(actual - wanted) <= 1;
                       })) {
                std::fprintf(stderr, "[lava-map] Pixel %d,%d RGB %d,%d,%d expected %d,%d,%d ± 1\n", column, row,
                             color[0], color[1], color[2], expected[0], expected[1], expected[2]);
                return false;
            }
        }
    }
    return !ring || brightPixels >= 8;
}

} // namespace

bool verifyLavaMap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace simulation::planet;
    using render::world::packLavaMap;
    auto map = lavaMapFixture();
    const auto survey = render::world::readLavaMap(map);
    if (!survey || survey->columns[155].depositedMass != 32 * oneKilogram ||
        survey->columns[155].intervalMass != 18 * oneKilogram + 1 || survey->columns[155].pulses != 4 ||
        survey->columns[155].largestPulseIndex != 1 || survey->peakMass != 256 * oneKilogram) {
        std::fprintf(stderr, "[lava-map] Inexact sums, repeated interval or wrong marker\n");
        return false;
    }
    motionMap::MotionMapReadback readback;
    if (!readback.initialize(graphicsDevice)) {
        return false;
    }
    engine::camera::CameraState camera;
    camera.orbitalAzimuthRadians = 3.08;
    camera.orbitalElevationRadians = 0.04f;
    camera.orbitalDistanceUnits = 17.f;
    camera.orbitalFlatCenterLongitudeRadians = -3.08f;
    camera.orbitalFlatCenterLatitudeRadians = 0.04f;
    camera.orbitalFlatZoom = 6.f;
    const auto frames = [&](unsigned ringMarker) {
        const auto& markers = map.mantleFlow->faults->markers;
        for (bool flat : {false, true}) {
            camera.orbitalFlatMapEnabled = flat;
            for (bool grid : {false, true}) {
                if (!readback.draw(camera, map, Mode::Lava, grid, [&](const auto* pixels) {
                        const auto site = [&](unsigned marker, Color color) {
                            return checkSite(readback.target, pixels, camera, markers[marker].direction, color,
                                             ringMarker == marker);
                        };
                        // One eighth of the peak hits the middle swatch of the cube root scale.
                        return site(6, {228, 129, 128}) && site(7, {228, 129, 128}) && site(8, {255, 242, 174}) &&
                               checkSite(readback.target, pixels, camera,
                                         simulation::sphere::computeDirectionFromGeographicDegrees(5.5, -174.5),
                                         {19, 25, 39}, false);
                    })) {
                    std::fprintf(stderr, "[lava-map] Ring %u, flat %d, grid %d\n", ringMarker, flat, grid);
                    return false;
                }
            }
        }
        return true;
    };
    if (!frames(7)) {
        return false;
    }
    // Same visual revision, same inventory. Tie exactly, list the higher marker first.
    auto tied = std::make_shared<MantleFlow>(*map.mantleFlow);
    --tied->lavaPulses[1].delivered.mass;
    std::ranges::reverse(tied->lavaPulses);
    map.mantleFlow = tied;
    if (!frames(6)) {
        return false;
    }
    auto quiet = std::make_shared<MantleFlow>(*tied);
    quiet->lavaPulses.clear();
    map.mantleFlow = quiet;
    if (!frames(0)) {
        return false;
    }
    auto moved = std::make_shared<FaultState>(*quiet->faults);
    moved->markers[6].direction = map.grid->cellDirections[144];
    moved->markers[7].direction = map.grid->cellDirections[144];
    auto closing = std::make_shared<MantleFlow>(*quiet);
    closing->faults = moved;
    map.mantleFlow = closing;
    const auto after = render::world::readLavaMap(map);
    if (!after || after->columns[155].depositedMass || after->columns[144].depositedMass != 288 * oneKilogram ||
        after->columns[144].pulses != 21 || after->columns[144].intervalMass) {
        std::fprintf(stderr, "[lava-map] A moving deposit stayed at its source or became a new pulse\n");
        return false;
    }
    auto invalid = std::make_shared<world::MaterialInventory>(*map.inventory);
    map.inventory = invalid;
    invalid->magma.lava[0].markerIndex = 7;
    if (!packLavaMap(map).empty()) {
        return false;
    }
    invalid->magma.lava.clear();
    map.mantleFlow = tied;
    if (!packLavaMap(map).empty()) {
        return false;
    }
    map.mantleFlow.reset();
    if (!packLavaMap(map).empty() || render::world::availableDepthLayer(map, Mode::Lava) != Mode::NaturalSurface) {
        return false;
    }
    std::printf("[lava-map] 12 frames, two projections, exact counts, tie, quiet interval and moved stock PASS\n");
    return true;
}

} // namespace derivean::application::test
