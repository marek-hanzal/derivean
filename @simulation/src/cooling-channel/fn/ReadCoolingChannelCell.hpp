#pragma once

#include "cooling-channel/fn/CoolingChannelMass.hpp"
#include "cooling-channel/fn/CoolingChannelThermodynamics.hpp"
#include "cooling-channel/schema/CoolingChannelState.hpp"

namespace derivean::simulation::coolingChannel {

[[nodiscard]] inline double readCoolingChannelCellMassKilograms(const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry,
    const CoolingChannelState& state, std::size_t cell) noexcept {
    return columnMassPerMeter(geometry) * (geometry.referenceDepthMeters + state.channel.cellSurfaceOffsetsMeters[cell]);
}

[[nodiscard]] inline double readCoolingChannelCellTemperatureKelvin(const freeSurfaceChannel::FreeSurfaceChannelGeometry& geometry,
    const CoolingChannelMaterial& material, const CoolingChannelState& state, std::size_t cell) noexcept {
    return temperatureFromSpecificEnthalpy(state.cellEnthalpiesJoules[cell] /
        readCoolingChannelCellMassKilograms(geometry, state, cell), material);
}

} // namespace derivean::simulation::coolingChannel
