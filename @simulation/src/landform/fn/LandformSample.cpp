#include "landform/fn/LandformSample.hpp"

#include "geometry/constant/Sphere.hpp"
#include "grid/fn/DetailGrid.hpp"

#include <algorithm>
#include <array>

namespace derivean::landform {
namespace {

LandformLayers interpolateRelief(const Landform& landform, const grid::TriangleSample& point) {
    LandformLayers result{};
    for (size_t k = 0; k < point.v.size(); ++k) {
        const auto& source = landform.relief[point.v[k]];
        for (size_t layer = 0; layer < result.size(); ++layer)
            result[layer] += float(point.w[k] * source[layer]);
    }
    return result;
}

bool hasRelief(const Landform& landform, const grid::TriangleSample& coarse) {
    return landform.active[coarse.v[0]] || landform.active[coarse.v[1]] || landform.active[coarse.v[2]];
}

} // namespace

double broadReliefResolved(const grid::DetailGrid& grid, double footprintM) {
    // A regional footprint represents the parent balance. Coarse globe
    // triangles must not alias the signed relief by skipping fine vertices
    // (fade across [0.5, 1.0] fine spacings to respect Nyquist sampling).
    return 1.0 - std::clamp(2.0 * (footprintM / grid.meanSpacing) - 1.0, 0.0, 1.0);
}

LandformLayers sampleLandformLayers(const Landform& landform, const grid::TriangleSample& coarse,
                                    int32_t coarseFace) {
    if (!hasRelief(landform, coarse)) return {};
    return interpolateRelief(landform, grid::locateDetailTriangle(*landform.grid, coarse, nullptr, coarseFace));
}

void addBroadLandformRelief(const Landform& landform, const grid::TriangleSample& coarse,
                            geometry::Vec3 direction, double footprintM, int32_t coarseFace,
                            LandformSample& sample, OwnerExcessQuery excessQuery) {
    const auto& grid = *landform.grid;
    const double resolved = broadReliefResolved(grid, footprintM);
    if (resolved <= 0.0 || !hasRelief(landform, coarse)) return;
    const auto fine = grid::locateDetailTriangle(grid, coarse, nullptr, coarseFace);
    const auto& [a, b, c] = fine.v;
    if (landform.relief[a] == LandformLayers{} && landform.relief[b] == LandformLayers{}
        && landform.relief[c] == LandformLayers{}) return;

    std::array<std::array<double, 4>, 3> eff{};
    if (excessQuery.fn && footprintM > 0.0) {
        std::array<int32_t, 3> seenOwner{-1, -1, -1};
        std::array<std::array<double, 4>, 3> seenScale{};
        int seenCount = 0;
        const auto posScaleFor = [&](int32_t owner) -> std::array<double, 4> {
            for (int s = 0; s < seenCount; ++s)
                if (seenOwner[size_t(s)] == owner) return seenScale[size_t(s)];
            std::array<double, 4> scale{1.0, 1.0, 1.0, 1.0};
            const auto att = excessQuery.fn(excessQuery.ctx, owner, footprintM);
            if (att.attenuatedM3 != std::array<double, 4>{}) {
                std::array<double, 4> surplus{}, net{}, moved{};
                for (int k = grid.ownerOffsets[size_t(owner)]; k < grid.ownerOffsets[size_t(owner) + 1]; ++k) {
                    const int32_t u = grid.ownedVertices[size_t(k)];
                    const double area = grid.area[size_t(u)];
                    const auto& r = landform.relief[size_t(u)];
                    for (size_t l = 0; l < 4; ++l) {
                        const double vol = double(r[l]) * area;
                        net[l] += vol;
                        moved[l] += std::abs(vol);
                        if (vol > 0.0) surplus[l] += vol;
                    }
                }
                for (size_t l = 0; l < 4; ++l) {
                    const double cut = att.totalCutM3[l];
                    const double drop = att.attenuatedM3[l];
                    // Only attenuate broad +C compensation when this owner's relief actually carries
                    // the balanced +cut compensation (net == +cut within float storage tolerance).
                    if (drop > 0.0 && surplus[l] > 0.0
                        && std::abs(net[l] - cut) <= 1.0e-4 * (moved[l] + cut)) {
                        scale[l] = std::clamp((surplus[l] - drop) / surplus[l], 0.0, 1.0);
                    }
                }
            }
            seenOwner[size_t(seenCount)] = owner;
            seenScale[size_t(seenCount)] = scale;
            ++seenCount;
            return scale;
        };
        for (size_t k = 0; k < 3; ++k) {
            const int32_t v = fine.v[k];
            const auto& h = landform.relief[size_t(v)];
            const auto scale = posScaleFor(grid.anchors[size_t(v)].owner);
            for (size_t l = 0; l < 4; ++l)
                eff[k][l] = h[l] > 0.0f ? double(h[l]) * scale[l] : double(h[l]);
        }
    } else {
        for (size_t k = 0; k < 3; ++k) {
            const auto& h = landform.relief[size_t(fine.v[k])];
            for (size_t l = 0; l < 4; ++l) eff[k][l] = double(h[l]);
        }
    }

    const std::array normals{cross(grid.centre[b], grid.centre[c]),
                             cross(grid.centre[c], grid.centre[a]),
                             cross(grid.centre[a], grid.centre[b])};
    const geometry::Vec3 normalSum = normals[0] + normals[1] + normals[2];
    double height = 0.0;
    for (size_t layer = 0; layer < 4; ++layer) {
        const double v = fine.w[0] * eff[0][layer] + fine.w[1] * eff[1][layer] + fine.w[2] * eff[2][layer];
        height += v;
        sample.layers[layer] += float(v * resolved);
    }
    geometry::Vec3 broadGradient;
    for (size_t k = 0; k < fine.v.size(); ++k) {
        const auto& h = eff[k];
        broadGradient = broadGradient + normals[k] * (h[0] + h[1] + h[2] + h[3] - height);
    }
    sample.gradient = sample.gradient + broadGradient * (resolved / (geometry::PlanetRadius * dot(direction, normalSum)));
}

} // namespace derivean::landform
