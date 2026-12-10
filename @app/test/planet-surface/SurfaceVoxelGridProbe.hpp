#pragma once

#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

struct SurfaceVoxelGridProbe {
    std::array<glm::dvec3, 4> pointsMeters;
    std::array<int, 4> brightness{};
};

template <typename ReadLuminance>
void readSurfaceVoxelGridProbe(SurfaceVoxelGridProbe& probe, const ReadLuminance& luminance,
                               const engine::surfaceExplorer::SurfaceExplorerView& view, unsigned width,
                               unsigned height) {
    const auto cameraUp = glm::cross(view.right, view.look);
    const double focalLengthPixels = 0.5 * height / std::tan(31.0 * std::numbers::pi / 180.0);
    for (std::size_t sample = 0; sample < probe.pointsMeters.size(); ++sample) {
        const auto offset = probe.pointsMeters[sample] - view.eyeMeters;
        const double scale = focalLengthPixels / glm::dot(offset, view.look);
        const auto column = static_cast<unsigned>(0.5 * width + scale * glm::dot(offset, view.right));
        const auto row = static_cast<unsigned>(0.5 * height - scale * glm::dot(offset, cameraUp));
        probe.brightness[sample] = luminance(row, column);
    }
}

[[nodiscard]] inline bool verifySurfaceVoxelGridProbe(const char* face, const std::array<int, 4>& gridOff,
                                                      const std::array<int, 4>& gridOn) {
    const int firstEdge = gridOff[0] - gridOn[0];
    const int secondEdge = gridOff[1] - gridOn[1];
    const int texelBoundary = gridOff[2] - gridOn[2];
    const int interior = gridOff[3] - gridOn[3];
    std::printf("[surface-voxel-grid] %s: edges %d/%d, texel boundary %d, interior %d\n", face, firstEdge, secondEdge,
                texelBoundary, interior);
    return firstEdge >= 8 && secondEdge >= 8 && texelBoundary == 0 && interior == 0;
}

} // namespace derivean::application::test
