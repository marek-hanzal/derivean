#include "sphere/fn/SphereLandform.hpp"

#include "geometry/constant/Sphere.hpp"
#include "sphere/fn/SphereDetailGrid.hpp"

#include <algorithm>

namespace derivean::sim {
namespace {

LandformLayers interpolateRelief(const SphereLandform& landform, const TriangleSample& point) {
    LandformLayers result{};
    for (size_t k = 0; k < point.v.size(); ++k) {
        const auto& source = landform.relief[point.v[k]];
        for (size_t layer = 0; layer < result.size(); ++layer)
            result[layer] += float(point.w[k] * source[layer]);
    }
    return result;
}

bool hasRelief(const SphereLandform& landform, const TriangleSample& coarse) {
    return landform.active[coarse.v[0]] || landform.active[coarse.v[1]] || landform.active[coarse.v[2]];
}

} // namespace

LandformLayers sampleSphereLandformLayers(const SphereLandform& landform, const TriangleSample& coarse,
                                          int32_t coarseFace) {
    if (!hasRelief(landform, coarse)) return {};
    return interpolateRelief(landform, locateSphereDetailTriangle(*landform.grid, coarse, nullptr, coarseFace));
}

LandformSample sampleSphereLandform(const SphereLandform& landform, const TriangleSample& coarse,
                                   Vec3 direction, double footprintM, int32_t coarseFace) {
    const auto& grid = *landform.grid;
    // A regional footprint represents the parent balance. Coarse globe
    // triangles must not alias the signed relief by skipping fine vertices.
    const double resolved = 1.0 - std::clamp(2.0 * (footprintM / grid.meanSpacing) - 1.0, 0.0, 1.0);
    if (resolved <= 0.0 || !hasRelief(landform, coarse)) return {};
    const auto fine = locateSphereDetailTriangle(grid, coarse, nullptr, coarseFace);
    const auto& [a, b, c] = fine.v;
    if (landform.relief[a] == LandformLayers{} && landform.relief[b] == LandformLayers{}
        && landform.relief[c] == LandformLayers{}) return {};

    LandformSample sample{interpolateRelief(landform, fine)};
    const std::array normals{cross(grid.centre[b], grid.centre[c]),
                             cross(grid.centre[c], grid.centre[a]),
                             cross(grid.centre[a], grid.centre[b])};
    const Vec3 normalSum = normals[0] + normals[1] + normals[2];
    double height = 0.0;
    for (float& delta : sample.layers) {
        height += delta;
        delta *= float(resolved);
    }
    for (size_t k = 0; k < fine.v.size(); ++k) {
        const auto& h = landform.relief[fine.v[k]];
        sample.gradient = sample.gradient + normals[k] * (double(h[0]) + h[1] + h[2] + h[3] - height);
    }
    sample.gradient = sample.gradient * (resolved / (PlanetRadius * dot(direction, normalSum)));
    return sample;
}

} // namespace derivean::sim
