#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

template <typename ReadLuminance>
[[nodiscard]] bool verifySurfaceWallTexels(const ReadLuminance& luminance,
                                           const engine::surfaceExplorer::SurfaceExplorerView& view,
                                           double wallEastMeters, double layerHeightMeters, unsigned width,
                                           unsigned height) {
    using namespace engine::surfaceExplorer;
    constexpr double voxelWidthMeters = 1.0 / surfaceCellsPerMeter;
    constexpr unsigned texelsPerAxis = 8U;
    const double bottomMeters = std::floor(view.eyeMeters.y / layerHeightMeters) * layerHeightMeters;
    const double northMeters = std::floor(view.eyeMeters.z / voxelWidthMeters) * voxelWidthMeters;
    const double focalLengthPixels = 0.5 * height / std::tan(31.0 * std::numbers::pi / 180.0);
    const auto cameraUp = glm::cross(view.right, view.look);
    const auto read = [&](double column, double row) {
        const auto relative = glm::dvec3{wallEastMeters, bottomMeters + row * layerHeightMeters / texelsPerAxis,
                                         northMeters + column * voxelWidthMeters / texelsPerAxis} -
                              view.eyeMeters;
        const double scale = focalLengthPixels / glm::dot(relative, view.look);
        const auto pixelColumn = static_cast<unsigned>(0.5 * width + scale * glm::dot(relative, view.right));
        const auto pixelRow = static_cast<unsigned>(0.5 * height - scale * glm::dot(relative, cameraUp));
        return luminance(pixelRow, pixelColumn);
    };
    std::array<std::array<int, texelsPerAxis>, texelsPerAxis> measuredColors{};
    unsigned horizontalChanges = 0U;
    unsigned verticalChanges = 0U;
    unsigned constantInteriors = 0U;
    for (unsigned row = 0; row < texelsPerAxis; ++row) {
        for (unsigned column = 0; column < texelsPerAxis; ++column) {
            const int center = read(column + 0.5, row + 0.5);
            measuredColors[row][column] = center;
            constantInteriors += std::abs(center - read(column + 0.25, row + 0.25)) <= 1 &&
                                 std::abs(center - read(column + 0.75, row + 0.75)) <= 1;
            if (column > 0) {
                horizontalChanges += center != measuredColors[row][column - 1U];
            }
            if (row > 0) {
                verticalChanges += center != measuredColors[row - 1U][column];
            }
        }
    }
    const bool passed =
        constantInteriors == texelsPerAxis * texelsPerAxis && horizontalChanges > 20U && verticalChanges > 20U;
    std::printf("[planet-surface] eight texels per axis on a %.4f m × %.4f m wall face: %s (%u/%u transitions, %u/64 "
                "flat interiors)\n",
                voxelWidthMeters, layerHeightMeters, passed ? "PASS" : "FAIL", horizontalChanges, verticalChanges,
                constantInteriors);
    return passed;
}

} // namespace derivean::application::test
