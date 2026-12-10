#pragma once

#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline SurfaceVoxelColumn makeLidVoxelColumn(double freeVolumeChangeCubicMetersPerSquareMeter,
                                                           double solidDepthMeters,
                                                           double substrateVolumeChangeCubicMetersPerSquareMeter,
                                                           double radiusMeters) noexcept {
    const auto freeSurface = makeSurfaceVoxelColumn(freeVolumeChangeCubicMetersPerSquareMeter, radiusMeters);
    auto translated = substrateVolumeChangeCubicMetersPerSquareMeter == 0.0
                          ? freeSurface
                          : makeSurfaceVoxelColumn(freeVolumeChangeCubicMetersPerSquareMeter +
                                                       substrateVolumeChangeCubicMetersPerSquareMeter,
                                                   radiusMeters);
    if (solidDepthMeters > 0.0) {
        const auto freeBaseLayer =
            static_cast<std::int32_t>(std::llround(-solidDepthMeters * surfaceVoxelLayersPerMeter));
        const auto translationLayers = translated.topLayer - freeSurface.topLayer;
        // The entire occupied solid interval moves by one integer displacement.
        translated.solidBaseLayer = std::min(freeBaseLayer, freeSurface.topLayer) + translationLayers;
    }
    return translated;
}

} // namespace derivean::engine::surfaceExplorer
