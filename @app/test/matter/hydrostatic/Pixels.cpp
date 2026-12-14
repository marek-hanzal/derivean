#include "../GravityPixels.hpp"
#include "../GravityReport.hpp"
#include "Layout.hpp"
#include "Panel.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "section/fn/ThermalColor.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cstdio>

namespace derivean::application::test::hydrostatic {
namespace {
using engine::test::compare;
using engine::test::require;
using world::Vector3Double;

std::array<int, 3> colorAt(SDL_Surface* pixels, int column, int row) {
    Uint8 red{}, green{}, blue{}, alpha{};
    if (!SDL_ReadSurfacePixel(pixels, column, row, &red, &green, &blue, &alpha)) {
        throw std::runtime_error(std::format("cannot read S06 pixel ({},{})", column, row));
    }
    return {red, green, blue};
}

void silhouette(SDL_Surface* pixels, int centerColumn, int centerRowPixels, std::pair<int, int> step,
                double expectedMeters, double metersPerPixel, const char* view) {
    const auto [across, above] = step;
    const double spacing = std::hypot(across, above);
    const double expected = expectedMeters / metersPerPixel;
    const auto covered = [&](int offset) {
        return colorAt(pixels, centerColumn + offset * across, centerRowPixels - offset * above) !=
               std::array{12, 16, 21};
    };
    // Read through the last occupied center and require vacuum before any annotation beyond the object.
    const int limit = static_cast<int>((framingRadiusPixels + 4) / spacing);
    int last = limit;
    while (last > 0 && !covered(last)) {
        --last;
    }
    const auto label = std::format("S06 {} ({},{})", view, across, above);
    require(last > 0 && last < limit, label + " expected both iron and vacuum");
    const double measured = (last + 0.5) * spacing;
    // The physical boundary must lie between consecutive sampling centers.
    compare(measured, expected, label + " boundary pixels", 0.5 * spacing);
    std::puts(std::format("{} | S01 {:.9f} m, GPU [{:.3f}, {:.3f}] m, offset {:+.4f} px", label, expectedMeters,
                          last * spacing * metersPerPixel, (last + 1) * spacing * metersPerPixel, measured - expected)
                  .c_str());
}

// Find where projected tetrahedron edges cross a screen axis. For a convex triangle the
// last intersection is on one of its edges. No projected vertices or camera basis from the renderer.
double projectedLimit(const world::MaterialFields& fields, Vector3Double along, Vector3Double across) {
    double maximum = 0;
    for (const auto& extent : fields.extents) {
        for (const auto& first : extent.cornersMeters) {
            const double lower = world::computeDotProduct(first, across);
            if (lower > 0) {
                continue;
            }
            for (const auto& second : extent.cornersMeters) {
                const double upper = world::computeDotProduct(second, across);
                if (upper < 0 || upper == lower) {
                    continue;
                }
                const double distance = std::lerp(world::computeDotProduct(first, along),
                                                  world::computeDotProduct(second, along), -lower / (upper - lower));
                maximum = std::max(maximum, distance);
            }
        }
    }
    return maximum;
}

void checkCut(SDL_Surface* pixels, const Panel& panel, int row, double metersPerPixel) {
    // Stay below the markers and arrow. Look up the actual center of each sampled pixel in S01.
    constexpr int below = 16;
    for (const auto& observation : panel.observations) {
        const int offset =
            static_cast<int>(std::lround(observation.gravity.positionMeters.coordinateX / metersPerPixel));
        const auto location =
            gravity::checked(world::readPosition(panel.matter, {offset * metersPerPixel, -below * metersPerPixel, 0}));
        require(location.material.has_value() == observation.iron.has_value(), "S06 missing section witness");
        const auto actual = colorAt(pixels, sectionCenter + offset, row + below);
        if (!location.material) {
            require(actual == std::array{12, 16, 21}, "S06 unexpected material visible in vacuum");
            continue;
        }
        const auto expected = gravity::checked(render::thermalColor(
            panel.projection.blackbodyRadiances.at(location.material->point), gravity::gravityLighting, {0, 0, 1}));
        compare(actual[0], std::lround(255 * expected.r), "S06 section red", 1);
        compare(actual[1], std::lround(255 * expected.g), "S06 section green", 1);
        compare(actual[2], std::lround(255 * expected.b), "S06 section blue", 1);
    }
}

void checkEmission(SDL_Surface* pixels, const Panel& panel, SDL_Rect viewport) {
    // All four shells are isothermal. An unlit visible face must carry just the recovered emission.
    const auto color = gravity::checked(
        render::thermalColor(panel.projection.blackbodyRadiances.back(), gravity::gravityLighting, {0, 1, -1}));
    const auto matches = [](int channel, float encoded) {
        return std::abs(channel - std::lround(255 * encoded)) <= 1;
    };
    int count = 0;
    for (int row = 0; row < viewport.h; ++row) {
        for (int column = 0; column < viewport.w; ++column) {
            const auto [red, green, blue] = colorAt(pixels, viewport.x + column, viewport.y + row);
            if (matches(red, color.r) && matches(green, color.g) && matches(blue, color.b)) {
                ++count;
            }
        }
    }
    require(count > 0, "S06 missing emission from the unlit side");
    std::puts(std::format("S06 unlit emission ({}, {}, {}) ±1 in {} pixels", std::lround(255 * color.r),
                          std::lround(255 * color.g), std::lround(255 * color.b), count)
                  .c_str());
}
} // namespace

void checkPixels(SDL_Surface* pixels, const Panel& panel, std::size_t index, double metersPerPixel,
                 double arrowScaleSecondsSquared) {
    const int row = centerRow(index);
    for (std::size_t ray = 0; ray < directions.size(); ++ray) {
        silhouette(pixels, sectionCenter, row, directions[ray], panel.surfaceMeters[ray], metersPerPixel, "cut");
    }
    const Vector3Double right{4.0 / 5, 3.0 / 5, 0};
    const Vector3Double up{-12.0 / 25, 16.0 / 25, 15.0 / 25};
    for (const int sign : {-1, 1}) {
        const auto limit = [&](Vector3Double along, Vector3Double across) {
            return projectedLimit(*panel.matter->fields, world::scaleVector(along, sign), across);
        };
        silhouette(pixels, surfaceCenter, row, {sign, 0}, limit(right, up), metersPerPixel, "3D");
        silhouette(pixels, surfaceCenter, row, {0, sign}, limit(up, right), metersPerPixel, "3D");
    }
    checkCut(pixels, panel, row, metersPerPixel);
    checkEmission(pixels, panel, surfaceViewport(index));

    const auto& exterior = panel.observations.back().gravity;
    const auto& acceleration = exterior.sample.accelerationMetersPerSecondSquared;
    const double scale = arrowScaleSecondsSquared / metersPerPixel;
    const SDL_Rect region{sectionCenter + framingRadiusPixels + 1, row - 12, 72, 25};
    gravity::checkArrow(pixels, region, sectionCenter + 0.5 + outsidePixels - region.x, 12.5,
                        acceleration.coordinateX * scale, -acceleration.coordinateY * scale);
}
} // namespace derivean::application::test::hydrostatic
