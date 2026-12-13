#include "GpuContractTests.hpp"
#include "PlateFixture.hpp"
#include "globe/fn/ProjectOrbitalMapPoint.hpp"
#include "planet-session/fn/PlanetSessionMap.hpp"
#include "plate-map/fn/PackPlateMap.hpp"
#include "plate-map/fn/PlateAppearance.hpp"
#include "thermal-globe/MotionMapReadback.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifyPlateInspector(const render::device::GraphicsDevice& graphicsDevice,
                          const simulation::planet::PlanetState& planet);

bool verifyPlateMap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace motionMap;
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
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
    MotionMapReadback readback;
    if (!readback.initialize(graphicsDevice)) {
        return false;
    }
    const auto& target = readback.target;
    engine::camera::CameraState camera;
    camera.orbitalDistanceUnits = 20.f;
    const auto draw = [&](bool showGrid, const auto& check) {
        return readback.draw(camera, map, Mode::Plates, showGrid, check);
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
        readback.milliseconds);
    return verifyPlateInspector(graphicsDevice, planet);
}

} // namespace derivean::application::test
