#pragma once
#include "flight-terrain/FlightWalls.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::application::test::flightTerrain {
// Integrate cos(receiver) cos(source) dA / (pi distance²) from the centre pixel to the 0.5 × 0.25 m shelf.
// Coordinates in units of the receiver's 0.125 m height. Independent of direction sampling in the shader.
inline double viewFactor(int divisions) {
    const double spacing = 2. / divisions;
    double sum = 0;
    for (int row = 0; row < divisions; ++row) {
        for (int column = -divisions; column < divisions; ++column) {
            const double across = (column + 0.5) * spacing;
            const double depth = (row + 0.5) * spacing;
            const double squared = 1 + across * across + depth * depth;
            sum += depth / (squared * squared);
        }
    }
    return sum * spacing * spacing / std::numbers::pi;
}

inline render::VoxelMaterialTexture texture(const Coverage& coverage, std::uint32_t point) {
    const grid::ExposedContribution exposed{point, 1};
    return checked(render::selectVoxelMaterial({&exposed, 1}, *coverage.source.material)).value().texture;
}

inline Color expectedCorner(const Coverage& coverage, double factor,
                            const render::VoxelLighting& lighting = {0, {0, -1, 0}, 10000}) {
    const auto wall = texture(coverage, 0);
    const auto shelf = texture(coverage, static_cast<std::uint32_t>(coverage.source.material->size() - 1));
    const auto direction = world::normalizeVector(lighting.towardLight);
    const double irradiance = lighting.irradianceWattsPerSquareMeter;
    const double cosine = std::max(0., -direction.coordinateY);
    // Normal view of the open -Y wall. Mirror alignment equals the incidence cosine.
    const double exponent = 1 + 127 * std::pow(1. - wall.reflectanceAndRoughness[3], 2);
    const double highlight = wall.emissionAndGloss[3] * (exponent + 2) * std::pow(cosine, exponent) / 2;
    std::array<double, 3> radiance{};
    for (unsigned channel = 0; channel < 3; ++channel) {
        const auto diffuse = [channel](const auto& material) {
            return (1. - material.emissionAndGloss[3]) * material.reflectanceAndRoughness[channel];
        };
        const double direct = (diffuse(wall) + highlight) * cosine * irradiance / std::numbers::pi;
        const double incident = shelf.emissionAndGloss[channel] +
                                diffuse(shelf) * std::max(0., direction.coordinateZ) * irradiance / std::numbers::pi;
        radiance[channel] = std::max(0., wall.emissionAndGloss[channel] + direct + diffuse(wall) * incident * factor);
    }
    Color expected{};
    for (unsigned channel = 0; channel < 3; ++channel) {
        const double linear =
            radiance[channel] / (lighting.halfResponseWattsPerSquareMeterSteradian + std::ranges::max(radiance));
        const auto encoded = linear <= 0.0031308 ? 12.92 * linear : 1.055 * std::pow(linear, 1 / 2.4) - 0.055;
        expected[channel] = static_cast<int>(std::lround(255 * encoded));
    }
    return expected;
}

} // namespace derivean::application::test::flightTerrain
