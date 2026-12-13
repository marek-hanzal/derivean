#pragma once

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::engine::test {

inline bool verifySurfaceQuantization() {
    using namespace surfaceExplorer;
    const auto check = [](world::TerrainColumn section, SurfaceVoxelColumn expected) {
        const auto actual = quantizeSurfaceColumn(section);
        if (actual == expected && hasSurfaceGap(actual) == (expected.floorLayer < expected.ceilingLayer)) {
            return true;
        }
        std::fprintf(stderr,
                     "Surface/floor/ceiling %.17g/%.17g/%.17g m gave layers %d/%d/%d (gap %d), expected %d/%d/%d\n",
                     section.surfaceHeightMeters, section.floorHeightMeters, section.ceilingHeightMeters,
                     actual.topLayer, actual.floorLayer, actual.ceilingLayer, hasSurfaceGap(actual), expected.topLayer,
                     expected.floorLayer, expected.ceilingLayer);
        return false;
    };

    // Half-layer ties round away from the reference sphere. Move just one boundary by one representable step.
    const double belowHalfLayerMeters = std::nextafter(0.0625, 0.);
    const double belowOneAndHalfLayersMeters = std::nextafter(0.1875, 0.);
    return check({-0.1875}, {-2}) && check({0.3125, -0.1875, -0.1875}, {3}) &&
           check({-0.0625, -0.3125, -0.1875}, {-1, -3, -2}) && check({0.1875, -0.0625, 0.0625}, {2, -1, 1}) &&
           // A gap smaller than a voxel can either close or straddle a rounding boundary.
           check({0.1875, -belowHalfLayerMeters, belowHalfLayerMeters}, {2}) &&
           check({0.1875, belowHalfLayerMeters, 0.0625}, {2, 0, 1}) &&
           check({0.1875, -0.0625, -belowHalfLayerMeters}, {2, -1, 0}) &&
           // A roof without a surviving voxel leaves the floor as the exposed surface.
           check({0.1875, -0.0625, belowOneAndHalfLayersMeters}, {2, -1, 1}) &&
           check({0.1875, -0.0625, 0.1875}, {-1}) && check({belowOneAndHalfLayersMeters, -0.0625, 0.0625}, {-1});
}

inline bool verifySurfaceIntervals() {
    using namespace surfaceExplorer;
    if (!verifySurfaceQuantization()) {
        return false;
    }

    // Every solid profile and every distinct floor, ceiling and top in an eight-voxel window.
    constexpr std::int32_t lowestLayer = -4;
    constexpr std::int32_t highestLayer = 4;
    std::vector<SurfaceVoxelColumn> columns;
    for (auto top = lowestLayer; top <= highestLayer; ++top) {
        columns.push_back({top});
        for (auto floor = lowestLayer; floor < top; ++floor) {
            for (auto ceiling = floor + 1; ceiling < top; ++ceiling) {
                columns.push_back({top, floor, ceiling});
            }
        }
    }

    // The voxel beginning at layer L is solid below the floor or in the roof. A solid column has an empty gap range.
    const auto occupied = [](const SurfaceVoxelColumn& column, std::int32_t layer) {
        return layer < column.topLayer && (layer < column.floorLayer || layer >= column.ceilingLayer);
    };
    for (const auto& inside : columns) {
        for (const auto& outside : columns) {
            std::array<unsigned, highestLayer - lowestLayer> coverage{};
            bool validIntervals = true;
            forEachExposedSurfaceWall(inside, outside, [&](std::int32_t bottom, std::int32_t top) {
                if (bottom < lowestLayer || top > highestLayer || bottom >= top) {
                    std::fprintf(stderr,
                                 "Wall from top/floor/ceiling %d/%d/%d to %d/%d/%d spans [%d, %d), "
                                 "expected a positive interval within layers [%d, %d)\n",
                                 inside.topLayer, inside.floorLayer, inside.ceilingLayer, outside.topLayer,
                                 outside.floorLayer, outside.ceilingLayer, bottom, top, lowestLayer, highestLayer);
                    validIntervals = false;
                    return;
                }
                for (auto layer = bottom; layer < top; ++layer) {
                    ++coverage[layer - lowestLayer];
                }
            });
            if (!validIntervals) {
                return false;
            }
            for (auto layer = lowestLayer; layer < highestLayer; ++layer) {
                const unsigned expected = occupied(inside, layer) && !occupied(outside, layer) ? 1U : 0U;
                const auto actual = coverage[layer - lowestLayer];
                if (actual != expected) {
                    std::fprintf(
                        stderr,
                        "Wall from top/floor/ceiling %d/%d/%d to %d/%d/%d at layer %d gave %u faces, expected %u\n",
                        inside.topLayer, inside.floorLayer, inside.ceilingLayer, outside.topLayer, outside.floorLayer,
                        outside.ceilingLayer, layer, actual, expected);
                    return false;
                }
            }
        }
    }
    return true;
}

} // namespace derivean::engine::test
