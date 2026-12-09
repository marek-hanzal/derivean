#pragma once

#include "conductive-layer-column/fn/ReadConductiveLayer.hpp"
#include "free-surface-channel/schema/FreeSurfaceChannelState.hpp"
#include "layered-cooling-channel/schema/LayeredCoolingChannelState.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <span>

namespace derivean::simulation::layeredCoolingChannel {

[[nodiscard]] inline double columnMassKilograms(std::span<const conductiveLayerColumn::ConductiveLayer> layers) noexcept {
    return std::accumulate(layers.begin(), layers.end(), 0.0,
        [](double mass, const auto& layer) { return mass + layer.massKilograms; });
}

[[nodiscard]] inline freeSurfaceChannel::FreeSurfaceChannelState readLayeredChannelSurface(
    const LayeredCoolingChannelState& state, double massPerMeter, double referenceDepthMeters) {
    freeSurfaceChannel::FreeSurfaceChannelState surface{.faceVelocitiesMetersPerSecond = state.faceWeightedVelocitiesMetersPerSecond};
    surface.cellSurfaceOffsetsMeters.reserve(state.columns.size());
    for (const auto& column : state.columns) {
        surface.cellSurfaceOffsetsMeters.push_back(columnMassKilograms(column) / massPerMeter - referenceDepthMeters);
    }
    return surface;
}

[[nodiscard]] inline double readSolidSkinMeters(std::span<const conductiveLayerColumn::ConductiveLayer> layers,
    const conductiveLayerColumn::ConductiveColumnProperties& properties, double boundaryKelvin) noexcept {
    using namespace conductiveLayerColumn;
    const double solidus = properties.material.phase.solidusKelvin;
    if (boundaryKelvin >= solidus) return 0.0;
    double upperTemperature = boundaryKelvin;
    double upperDepth = 0.0;
    double depth = 0.0;
    for (const auto& layer : layers) {
        const double thickness = layerThicknessMeters(layer, properties);
        const double centerDepth = depth + 0.5 * thickness;
        const double temperature = layerTemperatureKelvin(layer, properties);
        if (temperature > solidus) {
            return upperDepth + (centerDepth - upperDepth) * (solidus - upperTemperature) / (temperature - upperTemperature);
        }
        upperTemperature = temperature;
        upperDepth = centerDepth;
        depth += thickness;
    }
    return depth;
}

[[nodiscard]] inline double measurePeakMobileSpeedMetersPerSecond(
    const LayeredCoolingChannelState& state) noexcept {
    double peak = 0.0;
    for (std::size_t face = 0; face < state.faceDepthWeights.size(); ++face) {
        if (state.faceDepthWeights[face] > 0.0) {
            peak = std::max(peak, std::abs(state.faceWeightedVelocitiesMetersPerSecond[face]) / state.faceDepthWeights[face]);
        }
    }
    return peak;
}

} // namespace derivean::simulation::layeredCoolingChannel
