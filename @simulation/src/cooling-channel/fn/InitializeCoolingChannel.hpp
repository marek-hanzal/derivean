#pragma once

#include "cooling-channel/fn/CoolingChannelMass.hpp"
#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"
#include "cooling-channel/schema/CoolingChannelState.hpp"

#include <utility>

namespace derivean::simulation::coolingChannel {

[[nodiscard]] inline CoolingChannelState initializeLiquidCoolingChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry, const CoolingChannelMaterial& material,
    freeSurfaceChannel::FreeSurfaceChannelState channel) {
    CoolingChannelState state{.channel = std::move(channel)};
    const double massPerMeter = columnMassPerMeter(geometry);
    const double initialEnthalpy = specificLiquidEnthalpy(material.phase.liquidusKelvin, material);
    state.cellEnthalpiesJoules.reserve(state.channel.cellSurfaceOffsetsMeters.size());
    for (double offset : state.channel.cellSurfaceOffsetsMeters) {
        state.cellEnthalpiesJoules.push_back(initialEnthalpy * massPerMeter * (geometry.referenceDepthMeters + offset));
    }
    state.faceDepthWeights.assign(state.channel.faceVelocitiesMetersPerSecond.size(), 1.0);
    return state;
}

} // namespace derivean::simulation::coolingChannel
