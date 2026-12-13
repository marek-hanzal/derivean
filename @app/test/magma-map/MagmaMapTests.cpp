#include "GpuContractTests.hpp"
#include "MantleMapFixture.hpp"
#include "SupportMapFixture.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "magma-map/fn/PackMagmaMap.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "thermal-globe/MotionMapReadback.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world-balance/constant/Resolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <initializer_list>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::application::test {
namespace {

using simulation::planet::MagmaPath;
using Color = std::array<int, 3>;
constexpr auto magma = engine::camera::OrbitalDiagnosticOverlayMode::Magma;

// Independent display swatches. A quarter of peak delivery lands at the middle stop of the square-root ramp.
constexpr Color inactive{22, 26, 34};
constexpr Color intrusion{163, 99, 230};
constexpr Color quarterPeak{255, 151, 34};
constexpr Color peak{255, 226, 91};

MagmaPath makePath(std::uint32_t cell, std::uint32_t marker, double latitudeDegrees, double longitudeDegrees,
                   world::QuantityCount extracted, world::QuantityCount delivered) {
    return {.cellIndex = cell,
            .markerIndex = marker,
            .direction = simulation::sphere::computeDirectionFromGeographicDegrees(latitudeDegrees, longitudeDegrees),
            .transfer = {.extracted = {.mass = extracted}, .delivered = {.mass = delivered}}};
}

struct ExpectedTrace {
    const MagmaPath& path;
    Color fill;
    bool ring;
};

bool checkTrace(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels,
                const engine::camera::CameraState& camera, const ExpectedTrace& expected) {
    const auto& direction = expected.path.direction;
    const auto projected = engine::globe::projectOrbitalMapPoint(
        camera, motionMap::aspect, {direction.coordinateX, direction.coordinateY, direction.coordinateZ});
    if (!projected) {
        std::fprintf(stderr, "[magma-map] Missing projection for marker %u\n", expected.path.markerIndex);
        return false;
    }
    const double centerColumn = projected->x * motionMap::width;
    const double centerRow = projected->y * motionMap::height;
    constexpr int margin = 8;
    if (!(centerColumn >= margin && centerColumn < motionMap::width - margin && centerRow >= margin &&
          centerRow < motionMap::height - margin)) {
        std::fprintf(stderr, "[magma-map] Trace outside sample area at %.2f,%.2f\n", centerColumn, centerRow);
        return false;
    }

    // These cells span over 80 pixels. The white ring has a 5 px radius at 800 x 600.
    // Require ink on all sides at the projected trace, with one pixel for antialiasing.
    std::array<bool, 4> quadrants{};
    for (int row = static_cast<int>(centerRow) - margin; row <= static_cast<int>(centerRow) + margin; ++row) {
        for (int column = static_cast<int>(centerColumn) - margin; column <= static_cast<int>(centerColumn) + margin;
             ++column) {
            const auto color = target.readRgb(pixels, column, row);
            const double horizontal = column + 0.5 - centerColumn;
            const double vertical = row + 0.5 - centerRow;
            const double radius = std::hypot(horizontal, vertical);
            if (expected.ring && std::abs(radius - 5.) <= 2.) {
                if (*std::ranges::min_element(color) >= 190 && std::abs(radius - 5.) <= 1.) {
                    quadrants[2 * (vertical > 0.) + (horizontal > 0.)] = true;
                }
                continue;
            }
            // Outside the stroke and its outline the fill may only differ by UNORM rounding.
            if (!std::ranges::equal(color, expected.fill, [](int actual, int wanted) {
                    return std::abs(actual - wanted) <= 1;
                })) {
                std::fprintf(stderr, "[magma-map] Cell %u marker %u at %d,%d got %d,%d,%d expected %d,%d,%d ± 1\n",
                             expected.path.cellIndex, expected.path.markerIndex, column, row, color[0], color[1],
                             color[2], expected.fill[0], expected.fill[1], expected.fill[2]);
                return false;
            }
        }
    }
    if (expected.ring && std::ranges::find(quadrants, false) != quadrants.end()) {
        std::fprintf(stderr, "[magma-map] Cell %u marker %u missing ring at %.2f,%.2f (quadrants %d%d%d%d)\n",
                     expected.path.cellIndex, expected.path.markerIndex, centerColumn, centerRow, quadrants[0],
                     quadrants[1], quadrants[2], quadrants[3]);
        return false;
    }
    return true;
}

} // namespace

bool verifyMagmaMap(const render::device::GraphicsDevice& graphicsDevice) {
    const auto initial = smallMapFixture();
    if (!initial) {
        return false;
    }
    auto map = buildPlanetSessionMap(mantleMapFixture(*initial, 1), 12, 2, 1, 750., magma);
    motionMap::MotionMapReadback readback;
    if (!map || !map->mantleFlow || !readback.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[magma-map] Could not prepare interval and readback\n");
        return false;
    }
    // Look across the antimeridian with an offset camera in both projections.
    engine::camera::CameraState camera;
    camera.orbitalAzimuthRadians = 3.08;
    camera.orbitalElevationRadians = 0.04f;
    camera.orbitalDistanceUnits = 17.f;
    camera.orbitalFlatCenterLongitudeRadians = -3.08f;
    camera.orbitalFlatCenterLatitudeRadians = 0.04f;
    camera.orbitalFlatZoom = 6.f;

    unsigned frames = 0;
    const auto interval = [&](const char* name, std::vector<MagmaPath> paths,
                              std::initializer_list<ExpectedTrace> samples) {
        // Only the interval owner changes. Reuse the upload buffer, grid, inventory and visual revision.
        auto flow = std::make_shared<simulation::planet::MantleFlow>(*map->mantleFlow);
        flow->start = simulation::time::advanceSimulationClock(flow->start, flow->durationSeconds);
        flow->magmaPaths = std::move(paths);
        map->mantleFlow = std::move(flow);
        for (const bool flat : {false, true}) {
            camera.orbitalFlatMapEnabled = flat;
            for (const bool grid : {false, true}) {
                if (!readback.draw(camera, *map, magma, grid, [&](const auto* pixels) {
                        return std::ranges::all_of(samples, [&](const ExpectedTrace& sample) {
                            return checkTrace(readback.target, pixels, camera, sample);
                        });
                    })) {
                    std::fprintf(stderr, "[magma-map] %s failed flat=%d grid=%d\n", name, flat, grid);
                    return false;
                }
                ++frames;
            }
        }
        return true;
    };

    // Four opening traces in column 155. A single count at these masses disappears in binary64.
    // Rank by delivered counts, then extracted counts, then lowest marker index.
    constexpr world::QuantityCount kilogram = world::UnsignedCount{1} << static_cast<unsigned>(world::massFractionBits);
    constexpr auto arrival = 16 * kilogram + 1;
    const auto lessDelivered = makePath(155, 19, 2.5, 177.5, 48 * kilogram, arrival - 1);
    const auto lessExtracted = makePath(155, 20, 6.5, 177.5, 24 * kilogram - 1, arrival);
    const auto selected = makePath(155, 21, 6.5, 173.5, 24 * kilogram, arrival);
    const auto tied = makePath(155, 22, 2.5, 173.5, 24 * kilogram, arrival);
    const auto largest = makePath(144, 23, -2.5, -173.5, 80 * kilogram, 4 * arrival);
    const auto frozen = makePath(145, 24, 5.5, -174.5, 96 * kilogram, 0);
    const auto blocked = makePath(154, 25, -6.5, 177.5, 0, 0);
    // A one-count change swaps the winning direction without changing any column color or path count.
    auto promoted = tied;
    ++promoted.transfer.extracted.mass;
    if (!interval("competing paths", {lessDelivered, lessExtracted, selected, tied, largest, frozen, blocked},
                  {{lessDelivered, quarterPeak, false},
                   {lessExtracted, quarterPeak, false},
                   {selected, quarterPeak, true},
                   {tied, quarterPeak, false},
                   {largest, peak, true},
                   {frozen, intrusion, true},
                   {blocked, inactive, false}}) ||
        !interval("same fill, new trace", {lessDelivered, lessExtracted, selected, promoted, largest, frozen, blocked},
                  {{selected, quarterPeak, false}, {promoted, quarterPeak, true}, {largest, peak, true}}) ||
        !interval("new peak", {tied}, {{tied, peak, true}, {largest, inactive, false}, {frozen, inactive, false}}) ||
        !interval("no arrivals", {frozen, blocked},
                  {{tied, inactive, false}, {frozen, intrusion, true}, {blocked, inactive, false}}) ||
        !interval("quiet interval", {}, {{frozen, inactive, false}, {blocked, inactive, false}})) {
        return false;
    }

    // A valid neighbor cannot make a partial or mislocated survey displayable.
    const auto rejects = [&](const MagmaPath& invalid) {
        auto flow = std::make_shared<simulation::planet::MantleFlow>(*map->mantleFlow);
        flow->magmaPaths = {invalid, largest};
        map->mantleFlow = std::move(flow);
        return render::world::packMagmaMap(*map).empty();
    };
    auto misplaced = selected;
    misplaced.cellIndex = frozen.cellIndex;
    auto overdrawn = selected;
    overdrawn.transfer.delivered.mass = overdrawn.transfer.extracted.mass + 1;
    if (!rejects(misplaced) || !rejects(overdrawn)) {
        std::fprintf(stderr, "[magma-map] Accepted a wrong cell or delivery above extraction\n");
        return false;
    }
    map->mantleFlow.reset();
    if (!render::world::packMagmaMap(*map).empty() ||
        render::world::availableDepthLayer(*map, magma) !=
            engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface) {
        std::fprintf(stderr, "[magma-map] Missing interval appeared as measured transport\n");
        return false;
    }
    std::printf("[magma-map] %u frames across the date line, both projections, last readback %.3f ms\n", frames,
                readback.milliseconds);
    return true;
}

} // namespace derivean::application::test
