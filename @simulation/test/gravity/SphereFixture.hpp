#pragma once

#include "SimulationTestSupport.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test::gravitySpheres {

struct SyntheticCell {
    world::Vector3Double centroidMeters{};
    double volumeCubicMeters = 1.0;
    double massKilograms = 1.0;
    std::uint32_t component = 2U;
};

[[nodiscard]] inline gravity::GravityView assembleCells(std::span<const SyntheticCell> cells) {
    auto fields = std::make_shared<world::MaterialFields>();
    fields->revision = 1U;
    const std::size_t count = cells.size();
    fields->centroidMeters.reserve(count);
    fields->volumeCubicMeters.reserve(count);
    fields->internalEnergyJoules.assign(count, 0.0);
    fields->momentumKilogramMetersPerSecond.assign(count, {});
    fields->componentOffsets.reserve(count + 1U);
    fields->components.reserve(count);
    for (std::size_t index = 0U; index < count; ++index) {
        fields->componentOffsets.push_back(index);
        fields->centroidMeters.push_back(cells[index].centroidMeters);
        fields->volumeCubicMeters.push_back(cells[index].volumeCubicMeters);
        fields->components.push_back({cells[index].component, cells[index].massKilograms});
    }
    fields->componentOffsets.push_back(count);
    auto field = gravity::assembleGravityField(std::move(fields));
    if (!field) {
        throw std::runtime_error("assembleGravityField failed: " + field.error());
    }
    return std::move(*field);
}

[[nodiscard]] inline SyntheticCell makeCubeCell(world::Vector3Double centerMeters, double edgeMeters,
                                                double massKilograms) noexcept {
    return SyntheticCell{centerMeters, edgeMeters * edgeMeters * edgeMeters, massKilograms, 2U};
}

} // namespace derivean::simulation::test::gravitySpheres
