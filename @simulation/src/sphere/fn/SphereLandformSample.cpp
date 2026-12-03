#include "sphere/fn/SphereLandform.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/SphereChannelMesh.hpp"
#include "grid/fn/DetailGrid.hpp"

#include <algorithm>

namespace derivean::sim {
namespace {

LandformLayers interpolateRelief(const SphereLandform& landform, const grid::TriangleSample& point) {
    LandformLayers result{};
    for (size_t k = 0; k < point.v.size(); ++k) {
        const auto& source = landform.relief[point.v[k]];
        for (size_t layer = 0; layer < result.size(); ++layer)
            result[layer] += float(point.w[k] * source[layer]);
    }
    return result;
}

bool hasRelief(const SphereLandform& landform, const grid::TriangleSample& coarse) {
    return landform.active[coarse.v[0]] || landform.active[coarse.v[1]] || landform.active[coarse.v[2]];
}

} // namespace

LandformLayers sampleSphereLandformLayers(const SphereLandform& landform, const grid::TriangleSample& coarse,
                                          int32_t coarseFace) {
    if (!hasRelief(landform, coarse)) return {};
    return interpolateRelief(landform, grid::locateDetailTriangle(*landform.grid, coarse, nullptr, coarseFace));
}

LandformSample sampleSphereLandform(const SphereLandform& landform, const grid::TriangleSample& coarse,
                                   geometry::Vec3 direction, double footprintM, int32_t coarseFace) {
    const auto& grid = *landform.grid;
    LandformSample sample;
    if (landform.channels)
        sample = sampleSphereChannelTerrain(*landform.channels, *grid.coarse, coarse, direction, footprintM, coarseFace);
    // A regional footprint represents the parent balance. Coarse globe
    // triangles must not alias the signed relief by skipping fine vertices
    // (fade across [0.5, 1.0] fine spacings to respect Nyquist sampling).
    const double resolved = 1.0 - std::clamp(2.0 * (footprintM / grid.meanSpacing) - 1.0, 0.0, 1.0);
    if (resolved <= 0.0 || !hasRelief(landform, coarse)) return sample;
    const auto fine = grid::locateDetailTriangle(grid, coarse, nullptr, coarseFace);
    const auto& [a, b, c] = fine.v;
    if (landform.relief[a] == LandformLayers{} && landform.relief[b] == LandformLayers{}
        && landform.relief[c] == LandformLayers{}) return sample;

    const auto broad = interpolateRelief(landform, fine);
    const std::array normals{cross(grid.centre[b], grid.centre[c]),
                             cross(grid.centre[c], grid.centre[a]),
                             cross(grid.centre[a], grid.centre[b])};
    const geometry::Vec3 normalSum = normals[0] + normals[1] + normals[2];
    double height = 0.0;
    for (size_t layer = 0; layer < broad.size(); ++layer) {
        height += broad[layer];
        sample.layers[layer] += float(broad[layer] * resolved);
    }
    geometry::Vec3 broadGradient;
    for (size_t k = 0; k < fine.v.size(); ++k) {
        const auto& h = landform.relief[fine.v[k]];
        broadGradient = broadGradient + normals[k] * (double(h[0]) + h[1] + h[2] + h[3] - height);
    }
    sample.gradient = sample.gradient + broadGradient * (resolved / (geometry::PlanetRadius * dot(direction, normalSum)));
    return sample;
}

} // namespace derivean::sim
