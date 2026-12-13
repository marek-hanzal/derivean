#include "world-lava/fn/LavaStencil.hpp"

#include "world-lava/fn/LavaProfile.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

bool append(LavaRelief& relief, const LavaLobe& lobe) {
    auto& stencil = relief.stencils.back();
    if (stencil.vent != lobe.direction) {
        return false;
    }
    const double inner = lobe.innerRadiusMeters * lobe.innerRadiusMeters;
    const double outer = lobe.radiusMeters * lobe.radiusMeters;
    std::size_t index = 0;
    if (inner > 0.) {
        while (index < stencil.bearingCount && stencil.bearings[index] != lobe.axis) {
            ++index;
        }
        if (index == lavaSectors) {
            return false;
        }
        if (index == stencil.bearingCount) {
            stencil.bearings[stencil.bearingCount++] = lobe.axis;
        }
    }
    if (!stencil.bandCount || relief.bands.back().innerSquared != inner || relief.bands.back().outerSquared != outer ||
        relief.bands.back().count == lavaSectors) {
        relief.bands.push_back({outer, inner});
        ++stencil.bandCount;
    }
    auto& band = relief.bands.back();
    band.indices[band.count] = static_cast<std::uint8_t>(index);
    band.coefficients[band.count++] = lavaCoefficientMeters(lobe);
    return true;
}

} // namespace

void indexLavaStencils(LavaRelief& relief) {
    relief.stencils.clear();
    relief.bands.clear();
    relief.stencilOffsets.clear();
    if (relief.indices.empty()) {
        return;
    }
    relief.bands.reserve(relief.indices.size() / lavaSectors);
    relief.stencils.reserve(relief.indices.size() / lavaStations);
    relief.stencilOffsets.reserve(relief.offsets.size());
    relief.stencilOffsets.push_back(0);
    for (std::size_t cell = 1; cell < relief.offsets.size(); ++cell) {
        for (auto position = relief.offsets[cell - 1]; position < relief.offsets[cell]; ++position) {
            const auto& lobe = relief.lobes[relief.indices[position]];
            if (position == relief.offsets[cell - 1] || !append(relief, lobe)) {
                relief.stencils.push_back({.vent = lobe.direction, .firstBand = relief.bands.size()});
                append(relief, lobe);
            }
        }
        relief.stencilOffsets.push_back(relief.stencils.size());
    }
}

double sampleLavaStencils(const LavaRelief& relief, std::uint32_t cell, Vector3Double direction,
                          double referenceSquared) noexcept {
    double height = 0.;
    const auto end = relief.stencilOffsets[cell + 1];
    for (auto position = relief.stencilOffsets[cell]; position < end; ++position) {
        const auto& stencil = relief.stencils[position];
        const auto displacement = subtractVectors(direction, stencil.vent);
        const double squared = referenceSquared * computeVectorLengthSquared(displacement);
        const auto tangent = projectOntoTangentPlane(displacement, stencil.vent);
        const double norm = computeVectorLengthSquared(tangent);
        std::array<double, lavaSectors> weights{};
        for (std::size_t index = 0; index < stencil.bearingCount; ++index) {
            const double along = computeDotProduct(tangent, stencil.bearings[index]);
            if (along > 0.) {
                weights[index] = lavaBearingWeight(along, norm);
            }
        }
        const auto limit = stencil.firstBand + stencil.bandCount;
        for (auto index = stencil.firstBand; index < limit; ++index) {
            const auto& band = relief.bands[index];
            const double outer = band.outerSquared;
            if (squared >= outer) {
                continue;
            }
            const double inner = band.innerSquared;
            const double radial = lavaRadialWeight(squared, inner, outer);
            for (std::size_t part = 0; part < band.count; ++part) {
                const double factor = inner == 0. ? 1. : weights[band.indices[part]];
                height += (band.coefficients[part] * factor) * radial;
            }
        }
    }
    return height;
}

} // namespace derivean::world
