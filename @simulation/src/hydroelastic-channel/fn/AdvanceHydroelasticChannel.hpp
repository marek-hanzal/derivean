#pragma once

#include "hydroelastic-channel/schema/HydroelasticChannelBalance.hpp"
#include "hydroelastic-channel/schema/HydroelasticChannelModel.hpp"
#include "hydroelastic-channel/schema/HydroelasticChannelStep.hpp"
#include "hydroelastic-channel/schema/HydroelasticChannelWorkspace.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::hydroelasticChannel {

[[nodiscard]] std::optional<HydroelasticChannelModel> prepareHydroelasticChannel(
    const freeSurfaceChannel::FreeSurfaceChannelGeometry& liquidGeometry, std::span<const double> lidThicknessesMeters,
    double lidDensityKilogramsPerCubicMeter, double youngModulusPascals, double poissonRatio, double stepSeconds);

[[nodiscard]] bool advanceHydroelasticChannel(const HydroelasticChannelModel& model,
    const freeSurfaceChannel::FreeSurfaceChannelState& current, HydroelasticChannelStep& trial,
    HydroelasticChannelWorkspace& workspace);

[[nodiscard]] HydroelasticChannelBalance measureHydroelasticChannel(const HydroelasticChannelModel& model,
    const freeSurfaceChannel::FreeSurfaceChannelState& state) noexcept;

} // namespace derivean::simulation::hydroelasticChannel
