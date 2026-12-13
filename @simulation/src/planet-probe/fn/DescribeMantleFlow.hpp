#pragma once

#include "mantle-flow/schema/MantleFlow.hpp"
#include "planet-probe/fn/DescribeFrame.hpp"
#include "world-grid/fn/Panel.hpp"

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeMantleFlow(const MantleFlow& flow, const world::WorldGrid& grid,
                                                       const world::VolumeAddress& address) {
    const auto [column, row, plane] = address.root;
    const auto cell = world::surfaceIndex(grid.panelWidth, address.block, column, row);
    const auto index = (plane - grid.transitionIntervals) * grid.totalCellCount + cell;
    const auto& response = flow.responses->at(index);
    const auto& motion = flow.motions->at(index);
    const auto& velocity = motion.velocityMetersPerSecond;
    const auto upward = flow.outwardHeatCounts.at(index);
    const auto received = index >= grid.totalCellCount ? flow.outwardHeatCounts.at(index - grid.totalCellCount) : 0;
    world::QuantityCount gain{};
    if (__builtin_sub_overflow(received, upward, &gain)) {
        return nullptr;
    }
    return {{"start", {{"epochSeconds", flow.start.epochSeconds}, {"localSeconds", flow.start.localSeconds}}},
            {"durationSeconds", flow.durationSeconds},
            {"densityKilogramsPerCubicMeter", response.densityKilogramsPerCubicMeter},
            {"buoyancyMetersPerSecondSquared", response.buoyancyMetersPerSecondSquared},
            {"dynamicViscosityPascalSeconds", response.dynamicViscosityPascalSeconds},
            {"expansivityPerKelvin", response.expansivityPerKelvin},
            {"velocityMetersPerSecond", describeCoordinates(velocity)},
            {"speedMetersPerSecond", std::hypot(velocity.coordinateX, velocity.coordinateY, velocity.coordinateZ)},
            {"radialMetersPerSecond", world::computeDotProduct(velocity, grid.cellDirections.at(cell))},
            {"outwardVolumeRateCubicMetersPerSecond", motion.outwardVolumeRateCubicMetersPerSecond},
            {"resolvedTransportApplied", false},
            {"upperMixingHeatJoules", world::internalEnergyJoules({.internalEnergy = upward})},
            {"mixingHeatGainJoules", world::internalEnergyJoules({.internalEnergy = gain})},
            {"upperMixingHeatCounts", world::encodeCount(upward)},
            {"mixingHeatGainCounts", world::encodeCount(gain)},
            {"fractionBits", world::internalEnergyFractionBits}};
}

} // namespace derivean::simulation::planet
