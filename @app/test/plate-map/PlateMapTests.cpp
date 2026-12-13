#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "PlateFixture.hpp"
#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "plate-map/fn/PackPlateMap.hpp"
#include "plate-map/fn/PlateAppearance.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyPlateInspector(const render::device::GraphicsDevice& graphicsDevice,
                          const simulation::planet::PlanetState& planet);

namespace {
using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
constexpr unsigned width = 800;
constexpr unsigned height = 600;
constexpr float aspect = static_cast<float>(width) / height;

bool nearColor(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels, unsigned column, unsigned row,
               glm::vec3 expected) {
    const auto color = target.readRgb(pixels, column, row);
    // Allow one step of UNORM rounding and partial coverage of a stroke.
    return std::abs(color[0] - 255.f * expected.r) < 12.f && std::abs(color[1] - 255.f * expected.g) < 12.f &&
           std::abs(color[2] - 255.f * expected.b) < 12.f;
}

bool checkArrow(const OffscreenGpuReadbackTarget& target, const std::uint8_t* pixels, int expectedLength, bool north) {
    // At 800x600 the first glyph is 26 px to the right and above the center.
    // Count the white shaft and the wings on either side, away from grid lines.
    int length = 0;
    int tail = 0;
    int tip = 0;
    for (int along = -15; along < 15; ++along) {
        bool shaft = false;
        for (int across = -5; across < 5; ++across) {
            const auto color =
                target.readRgb(pixels, 426 + (north ? across : along), north ? 273 - along : 274 + across);
            if (*std::ranges::min_element(color) > 155) {
                if (across == 0 || across == -1) {
                    shaft = true;
                } else if (along < 0) {
                    ++tail;
                } else {
                    ++tip;
                }
            }
        }
        length += shaft;
    }
    // A subpixel stroke can straddle two columns at each end.
    if (std::abs(length - expectedLength) > 2 || (expectedLength && tip <= tail + 3)) {
        std::fprintf(stderr, "%s arrow shaft %d px expected %d ± 2, wing counts tail %d tip %d\n",
                     north ? "North" : "East", length, expectedLength, tail, tip);
        return false;
    }
    return true;
}
} // namespace

bool verifyPlateMap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::world;
    using namespace simulation::planet;
    const auto planet = plateFixture();
    auto map = buildPlanetSessionMap(planet, 12, 2, 1, 750., Mode::Plates).value();
    const auto& survey = *map.mantleFlow->plateSurvey;
    const auto packed = packPlateMap(map);
    if (packed.empty() || packed[0] != packed[99] || packed[0] == packed[400] ||
        glm::vec3(packed[100]) != unassignedColor || maximumPlateSpeed(survey) < testPlateSpeed) {
        std::fprintf(stderr, "Missing region zero, separate regions or unassigned gray.\n");
        return false;
    }
    const auto layout = buildPreviewSpaceSkyLayout();
    auto* pipeline = acquireThermalGlobePipeline(graphicsDevice);
    SpaceSkyTextures sky;
    ThermalGlobeStorageBuffers buffers;
    OffscreenGpuReadbackTarget target;
    if (!pipeline || !sky.initialize(graphicsDevice) || !buffers.initialize(graphicsDevice) ||
        !target.initialize(graphicsDevice, width, height)) {
        return false;
    }
    double milliseconds{};
    engine::camera::CameraState camera;
    camera.orbitalDistanceUnits = 20.f;
    const auto draw = [&](bool showGrid, const auto& check) {
        auto* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (!commands) {
            return false;
        }
        if (!drawThermalGlobe(commands, target.colorTexture(), pipeline, sky, buffers, camera, aspect,
                              map.grid->planetRadiusMeters, layout, {}, &map, Mode::Plates, showGrid) ||
            !target.recordDownload(commands)) {
            SDL_CancelGPUCommandBuffer(commands);
            buffers.finishSubmission(false);
            return false;
        }
        bool submitted = false;
        const bool finished = target.submitAndWait(commands, &milliseconds, &submitted);
        buffers.finishSubmission(submitted);
        const auto* pixels = finished ? target.mapPixels() : nullptr;
        if (!pixels) {
            return false;
        }
        const bool verified = check(pixels);
        target.unmapPixels();
        return verified;
    };
    // Trace an opening, closing and sliding edge across three different panel joins.
    constexpr std::array cells{samplePlateCell, std::size_t{5}, std::size_t{59}};
    constexpr std::array sides{3U, 2U, 1U};
    for (std::size_t index = 0; index < cells.size(); ++index) {
        const auto& contact = survey.interfaces[survey.columns[cells[index]].interfaces[sides[index]]];
        const auto up = contact.geometry.up;
        camera.orbitalAzimuthRadians = std::atan2(up.coordinateZ, up.coordinateX);
        camera.orbitalElevationRadians = std::asin(up.coordinateY);
        for (const bool flat : {false, true}) {
            camera.orbitalFlatMapEnabled = flat;
            const auto position =
                engine::globe::projectOrbitalMapPoint(camera, aspect, {up.coordinateX, up.coordinateY, up.coordinateZ})
                    .value();
            for (const bool grid : {false, true}) {
                if (!draw(grid, [&](const auto* pixels) {
                        const auto column = static_cast<unsigned>(position.x * width);
                        const auto row = static_cast<unsigned>(position.y * height);
                        if (nearColor(target, pixels, column, row, plateBoundaryColors[index + 1])) {
                            return true;
                        }
                        const auto pixel = target.readRgb(pixels, column, row);
                        std::fprintf(stderr, "Edge %u to %u flat=%d grid=%d at %u,%u got %d,%d,%d expected %s\n",
                                     contact.edge.first, contact.edge.second, flat, grid, column, row, pixel[0],
                                     pixel[1], pixel[2], plateBoundaryLabels[index + 1]);
                        return false;
                    })) {
                    return false;
                }
            }
        }
    }
    camera.orbitalAzimuthRadians = 0.;
    camera.orbitalElevationRadians = 0.f;
    const auto arrows = [&](int length, bool north = false) {
        for (const bool flat : {false, true}) {
            camera.orbitalFlatMapEnabled = flat;
            if (!draw(false, [&](const auto* pixels) {
                    return checkArrow(target, pixels, length, north);
                })) {
                std::fprintf(stderr, "Arrow mismatch flat=%d\n", flat);
                return false;
            }
        }
        return true;
    };
    if (!arrows(26) || !draw(false, [&](const auto* pixels) {
            // At latitude -45 degrees the stationary +X/-Y join changes fill without a stroke.
            return nearColor(target, pixels, 400, 391, glm::vec3(packed[0])) &&
                   nearColor(target, pixels, 400, 392, glm::vec3(packed[300]));
        })) {
        std::fprintf(stderr, "Unexpected stroke across a stationary join.\n");
        return false;
    }
    const auto replace = [&](const auto& transform) {
        auto flow = std::make_shared<MantleFlow>(*map.mantleFlow);
        auto changed = std::make_shared<PlateSurvey>(*flow->plateSurvey);
        transform(*changed);
        flow->plateSurvey = std::move(changed);
        map.mantleFlow = std::move(flow);
    };
    // A disconnected pair on the empty panel must not recolor the other five panels.
    replace([](PlateSurvey& changed) {
        changed.columns[144].region = 144;
        changed.columns[145].region = 144;
    });
    const auto expanded = packPlateMap(map);
    if (expanded.size() != packed.size() || expanded[144] == packed[144] || expanded[144] != expanded[145]) {
        return false;
    }
    for (std::size_t cell = 0; cell < map.mantleFlow->plateSurvey->columns.size(); ++cell) {
        if (cell != 144 && cell != 145 && packed[cell] != expanded[cell]) {
            std::fprintf(stderr, "Adding a distant region recolored cell %zu.\n", cell);
            return false;
        }
    }
    // Same grid, revision and inventory. Quadruple the peak outside the view.
    replace([](PlateSurvey& changed) {
        auto& velocity = changed.layers.back().tangentVelocityMetersPerSecond;
        velocity = scaleVector(velocity, 4.);
        for (auto& column : changed.columns) {
            column.region.reset();
        }
    });
    if (!arrows(17) || !draw(false, [&](const auto* pixels) {
            return nearColor(target, pixels, 308, 300, unassignedColor) &&
                   nearColor(target, pixels, 400, 300, unassignedColor);
        })) {
        return false;
    }
    replace([](PlateSurvey& changed) {
        for (std::size_t cell = 0; cell < changed.columns.size(); ++cell) {
            changed.layers[3 * changed.columns.size() + cell] = changed.layers[cell];
        }
    });
    if (!arrows(26, true)) {
        return false;
    }
    replace([](PlateSurvey& changed) {
        std::ranges::fill(changed.layers, PlateLayerMotion{});
    });
    if (!arrows(0)) {
        return false;
    }
    replace([](PlateSurvey& changed) {
        changed.columns.front().interfaces.front() = 0xffffffffU;
    });
    if (!packPlateMap(map).empty()) {
        return false;
    }
    std::printf(
        "[plate-map] 12 edge samples, two projections, east arrows 26/17/0 px, north 26 px, last readback %.3f ms\n",
        milliseconds);
    return verifyPlateInspector(graphicsDevice, planet);
}

} // namespace derivean::application::test
