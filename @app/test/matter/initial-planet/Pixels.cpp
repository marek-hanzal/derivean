#include "../GravityReport.hpp"
#include "../hydrostatic/Projection.hpp"
#include "Layout.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "section/fn/ThermalColor.hpp"
#include <cstdio>

namespace derivean::application::test::initialPlanet {
namespace {
using engine::test::require;
using gravity::checked;
using hydrostatic::colorAt;
using hydrostatic::projectedLimit;
using hydrostatic::silhouette;
using Color = std::array<int, 3>;
constexpr Color background{12, 16, 21};

Color emission(const Panel& panel, const Probe& probe, double emissivity) {
    auto optics = lighting;
    optics.emissivity = emissivity;
    const auto radiance = panel.projection.blackbodyRadiances.at(probe.point);
    const auto color = checked(render::thermalColor(radiance, optics, {1, 0, 0}));
    const auto channel = [](float encoded) {
        return static_cast<int>(std::lround(255 * encoded));
    };
    return {channel(color.r), channel(color.g), channel(color.b)};
}

int difference(Color first, Color second) {
    return std::max({std::abs(first[0] - second[0]), std::abs(first[1] - second[1]), std::abs(first[2] - second[2])});
}

void checkColor(Color actual, Color expected, int column, int row) {
    if (difference(actual, expected) > 1 || std::ranges::max(actual) == 255) {
        throw std::runtime_error(std::format("S07 pixel ({},{}) measured ({},{},{}), expected ({},{},{}) ±1 "
                                             "without clipping",
                                             column, row, actual[0], actual[1], actual[2], expected[0], expected[1],
                                             expected[2]));
    }
}

void checkCut(SDL_Surface* pixels, const Panel& panel, int row, double scale) {
    const double surface = panel.probes.back().distanceMeters;
    silhouette(pixels, sectionColumn, row, {1, 0}, surface, scale, "S07 cut");
    for (const auto& probe : panel.probes) {
        // Step one full pixel inside the boundary for D. An edge pixel can lie in vacuum.
        const int offset =
            static_cast<int>(std::lround(probe.distanceMeters / scale)) - (probe.distanceMeters == surface ? 1 : 0);
        const auto location = checked(world::readPosition(panel.matter, {offset * scale, 0, 0}));
        require(location.fields == panel.projection.fields && location.material, "S07 missing cut sample");
        const int column = sectionColumn + offset;
        const auto expected = emission(panel, probe, lighting.emissivity);
        checkColor(colorAt(pixels, column, row), expected, column, row);
        std::puts(std::format("S07 cut ({}, {}) | emission ({}, {}, {}) ±1", column, row, expected[0], expected[1],
                              expected[2])
                      .c_str());
    }
}

Color checkSurface(SDL_Surface* pixels, const Panel& panel, std::size_t index, double scale) {
    const auto& fields = *panel.matter->fields;
    const int row = centerRow(index);
    // Independent horizontal axes for cameras at (-3,-4,0) and (+1,0,0), both with Z up.
    silhouette(pixels, surfaceColumn, row, {1, 0}, projectedLimit(fields, {0.8, -0.6, 0}, {0, 0, 1}), scale, "S07 3D");
    silhouette(pixels, nightColumn, row, {1, 0}, projectedLimit(fields, {0, 1, 0}, {0, 0, 1}), scale, "S07 unlit");
    const auto& outer = panel.probes.back();
    const auto expected = emission(panel, outer, lighting.emissivity);
    const auto night = viewport(nightColumn, index);
    int unlit = 0;
    int illuminated = 0;
    for (int vertical = 0; vertical < night.h; ++vertical) {
        for (int horizontal = 0; horizontal < night.w; ++horizontal) {
            const int column = night.x + horizontal;
            const int line = night.y + vertical;
            const auto actual = colorAt(pixels, column, line);
            if (actual != background) {
                // All front-facing outer facets have a negative light cosine from this camera.
                checkColor(actual, expected, column, line);
                ++unlit;
            }
            const auto oblique = colorAt(pixels, column + surfaceColumn - nightColumn, line);
            if (oblique != background && oblique[2] > expected[2] + 2) {
                ++illuminated;
            }
        }
    }
    const auto observed = colorAt(pixels, nightColumn, row);
    checkColor(observed, expected, nightColumn, row);
    require(illuminated > 0, "S07 no reflected light distinguishable from emission");
    std::puts(std::format("S07 {} K potential | {} illuminated pixels, {} unlit pixels ({}, {}, {}) ±1",
                          panel.potentialTemperatureKelvin, illuminated, unlit, observed[0], observed[1], observed[2])
                  .c_str());
    for (double emissivity : {0.2, 0.8}) {
        const auto [red, green, blue] = emission(panel, outer, emissivity);
        std::puts(std::format("  unlit at emissivity {}: ({}, {}, {})", emissivity, red, green, blue).c_str());
    }
    return observed;
}
} // namespace

void checkPixels(SDL_Surface* pixels, const std::array<Panel, 2>& panels, double metersPerPixel) {
    std::array<Color, 2> unlit{};
    for (std::size_t index = 0; index < panels.size(); ++index) {
        checkCut(pixels, panels[index], centerRow(index), metersPerPixel);
        unlit[index] = checkSurface(pixels, panels[index], index, metersPerPixel);
    }
    // A one-step conversion tolerance in each row cannot account for this difference.
    const int change = difference(unlit.front(), unlit.back());
    require(change > 2, std::format("S07 unlit change {} channel steps, expected more than two", change));
}
} // namespace derivean::application::test::initialPlanet
