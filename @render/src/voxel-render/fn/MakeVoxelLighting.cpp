#include "voxel-render/fn/MakeVoxelLighting.hpp"
#include "voxel-render/constant/VoxelTextureLayout.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render {
std::array<float, 4> passComponents(world::Vector3Double vector, double scalar) {
    return {static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
            static_cast<float>(vector.coordinateZ), static_cast<float>(scalar)};
}

bool finiteComponents(std::array<float, 4> vector) {
    return std::ranges::all_of(vector, [](float channel) {
        return std::isfinite(channel);
    });
}

std::optional<VoxelPassLighting> makeVoxelLighting(const VoxelLighting& light, world::Vector3Double towardCamera,
                                                   std::uint32_t textureHeight, LightReceiver receiver,
                                                   std::uint32_t textureWidth) {
    const auto [lightX, lightY, lightZ] = light.towardLight;
    const double lightScale = std::max({std::abs(lightX), std::abs(lightY), std::abs(lightZ)});
    // Leave room for the narrowest normalized specular lobe and the independent signed S04 emission.
    if (!(lightScale > 0) || !std::isfinite(lightScale) || !(light.irradianceWattsPerSquareMeter >= 0) ||
        !(light.reflectionExposure >= std::numeric_limits<float>::min()) ||
        light.reflectionExposure > std::numeric_limits<float>::max() ||
        light.irradianceWattsPerSquareMeter >
            std::numeric_limits<float>::max() / (64 * std::max(1., light.reflectionExposure)) ||
        !(light.halfResponseWattsPerSquareMeterSteradian >= std::numeric_limits<float>::min()) ||
        light.halfResponseWattsPerSquareMeterSteradian > std::numeric_limits<float>::max() || !textureHeight) {
        return std::nullopt;
    }
    // Divide before squaring so both subnormal and very large directions retain their angles.
    const world::Vector3Double scaledLight{lightX / lightScale, lightY / lightScale, lightZ / lightScale};
    const auto lightDirection = world::scaleVector(scaledLight, 1 / world::computeVectorLength(scaledLight));
    const bool occluded =
        light.emissionOnly || (receiver == LightReceiver::local && light.occluded && !light.shadowResolvedLocally);
    VoxelPassLighting lighting{passComponents(lightDirection, occluded ? 0 : light.irradianceWattsPerSquareMeter),
                               {static_cast<float>(light.halfResponseWattsPerSquareMeterSteradian),
                                static_cast<float>(textureWidth), 1.0f / static_cast<float>(textureHeight),
                                static_cast<float>(light.reflectionExposure)},
                               passComponents(towardCamera, 0)};
    if (!finiteComponents(lighting.directionAndIrradiance) || !finiteComponents(lighting.towardCamera)) {
        return std::nullopt;
    }
    return lighting;
}
} // namespace derivean::render
