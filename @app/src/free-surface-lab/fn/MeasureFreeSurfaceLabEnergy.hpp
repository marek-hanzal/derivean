#pragma once

#include "free-surface-channel/fn/MeasureFreeSurfaceChannel.hpp"
#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"
#include "layered-cooling-channel/fn/ReadLayeredChannel.hpp"

namespace derivean::application::freeSurfaceLab {

[[nodiscard]] inline double measureFreeSurfaceLabThermalEnergyJoules(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state) noexcept {
    double heat = state.radiatedJoules;
    for (const auto& column : state.columns) {
        for (const auto& layer : column) heat += layer.enthalpyJoules;
    }
    return heat;
}

[[nodiscard]] inline double measureFreeSurfaceLabEnergyJoules(
    const simulation::layeredCoolingChannel::LayeredCoolingChannelState& state) {
    const auto surface = simulation::layeredCoolingChannel::readLayeredChannelSurface(
        state, channelMassPerMeter, channelGeometry.referenceDepthMeters);
    const auto balance = measureFreeSurfaceChannel(channelGeometry, surface);
    return measureFreeSurfaceLabThermalEnergyJoules(state) + balance.kineticEnergyJoules + balance.potentialEnergyJoules;
}

} // namespace derivean::application::freeSurfaceLab
