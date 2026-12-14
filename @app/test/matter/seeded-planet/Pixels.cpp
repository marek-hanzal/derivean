#include "../GravityReport.hpp"
#include "../hydrostatic/Projection.hpp"
#include "../initial-planet/Layout.hpp"
#include "Panel.hpp"
#include "Scale.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <cstdio>

namespace derivean::application::test::seededPlanet {
namespace {
using engine::test::require;
using gravity::checked;
using hydrostatic::colorAt;

void checkColor(SDL_Surface* pixels, int column, int row, Color expected) {
    const auto actual = colorAt(pixels, column, row);
    for (std::size_t channel = 0; channel < actual.size(); ++channel) {
        engine::test::compare(actual[channel], expected[channel],
                              std::format("S08 pixel ({},{}) channel {}", column, row, channel), 1);
    }
}

// Independently follow the camera ray out of a filled convex body to the last occupied point.
void checkSurface(SDL_Surface* pixels, const Panel& panel, int row, SDL_Point offset, bool lit) {
    const auto start = onSection(offset);
    const auto distance = hydrostatic::findExitMeters(panel.matter, start, towardCamera, spanMeters);
    const auto position = world::addVectors(start, world::scaleVector(world::normalizeVector(towardCamera), distance));
    const auto query = checked(world::readPosition(panel.matter, position));
    require(query.material && query.fields == panel.projection.fields, "S08 missing exposed point");
    const auto point = query.material->point;
    const auto faces = world::volumePlanes(query.fields->extents.at(point));
    const auto nearest = std::ranges::min_element(faces, {}, [&](const auto& face) {
        return std::abs(world::planeEvaluation(face, position)) / world::computeVectorLength(face.inward);
    });
    const auto outward = world::scaleVector(nearest->inward, -1);
    const auto lighting = initialPlanet::lighting;
    require(world::computeDotProduct(outward, towardCamera) > 0 &&
                (world::computeDotProduct(outward, lighting.towardLight) > 0) == lit,
            "S08 expected a visible face with the requested illumination");
    const auto color = checked(render::thermalColor(panel.projection.blackbodyRadiances.at(point), lighting, outward));
    const auto channel = [](float encoded) {
        return static_cast<int>(std::lround(255 * encoded));
    };
    const Color expected{channel(color.r), channel(color.g), channel(color.b)};
    const int column = surfaceColumn + offset.x;
    const int line = row + offset.y;
    checkColor(pixels, column, line, expected);
    const auto [redChannel, greenChannel, blueChannel] = colorAt(pixels, column, line);
    std::puts(std::format("  {} ({}, {}) | point {}, {:.12g} K, RGB ({}, {}, {}) ±1", lit ? "lit" : "emission", column,
                          line, point, state(panel, point).temperatureKelvin, redChannel, greenChannel, blueChannel)
                  .c_str());
}

int channelDistance(Color first, Color second) {
    return std::max({std::abs(first[0] - second[0]), std::abs(first[1] - second[1]), std::abs(first[2] - second[2])});
}

void compareSilhouettes(SDL_Surface* pixels, int column) {
    const auto sample = [&](std::size_t index, int across, int down) {
        const auto rectangle = viewport(column, index);
        return colorAt(pixels, rectangle.x + across, rectangle.y + down);
    };
    constexpr Color background{12, 16, 21};
    int covered = 0;
    std::array<int, seeds.size()> changed{}, largestDifference{};
    for (int down = 0; down < width; ++down) {
        for (int across = 0; across < width; ++across) {
            const auto control = sample(0, across, down);
            covered += control != background;
            for (std::size_t index = 0; index < seeds.size(); ++index) {
                const auto actual = sample(index + 1, across, down);
                if ((control == background) != (actual == background)) {
                    throw std::runtime_error(std::format("S08 seed {} silhouette mismatch at column {} offset ({}, {})",
                                                         seeds[index], column, across, down));
                }
                changed[index] += actual != control;
                largestDifference[index] = std::max(largestDifference[index], channelDistance(actual, control));
            }
        }
    }
    require(covered > 0 && covered < width * width, "S08 expected both matter and vacuum");
    std::puts(std::format("S08 column {} | {} covered pixels, three identical masks, {} and {} pixels differ "
                          "from S07 by up to {} and {} channel steps",
                          column, covered, changed[0], changed[1], largestDifference[0], largestDifference[1])
                  .c_str());
}

void checkContrast(SDL_Surface* pixels, int column) {
    const auto sample = [&](std::size_t index, SDL_Point site) {
        return colorAt(pixels, column + site.x, centerRow(index) + site.y);
    };
    // Two one-step readback allowances cannot explain the difference.
    for (std::size_t index = 1; index <= seeds.size(); ++index) {
        require(channelDistance(sample(index, sites.front()), sample(index, sites.back())) > 2,
                std::format("S08 seed {} probes indistinguishable at column {}", seeds[index - 1], column));
    }
    for (const auto site : sites) {
        require(channelDistance(sample(1, site), sample(2, site)) > 2,
                std::format("S08 seeds indistinguishable at column {} offset ({}, {})", column, site.x, site.y));
    }
}
} // namespace

void checkPixels(SDL_Surface* pixels, const Comparison& panels) {
    for (std::size_t index = 0; index < panels.size(); ++index) {
        const auto& panel = panels[index];
        const int row = centerRow(index);
        checkSurface(pixels, panel, row, {-48, -11}, true);
        checkSurface(pixels, panel, row, {78, -11}, false);
        for (std::size_t site = 0; site < sites.size(); ++site) {
            const auto readings = values(panel, panels.front(), panel.probes[site].point);
            for (std::size_t field = 0; field < scales.size(); ++field) {
                checkColor(pixels, fieldColumns[field] + sites[site].x, row + sites[site].y,
                           colorFor(scales[field], readings[field]));
            }
        }
    }
    checkContrast(pixels, fieldColumns.front());
    checkContrast(pixels, fieldColumns.back());
    compareSilhouettes(pixels, surfaceColumn);
    for (const int column : fieldColumns) {
        compareSilhouettes(pixels, column);
    }
}
} // namespace derivean::application::test::seededPlanet
