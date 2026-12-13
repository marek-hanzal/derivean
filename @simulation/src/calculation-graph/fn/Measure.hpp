#pragma once
#include "calculation-graph/schema/ChangeLocation.hpp"
#include "calculation-graph/schema/Measurement.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <vector>

namespace derivean::simulation::interval {
struct LocalCoordinate;
struct IntervalPosition;
} // namespace derivean::simulation::interval

namespace derivean::simulation::graph {
template <Quantity quantity> consteval auto measure() {
    if constexpr (quantity == Quantity::components) {
        return Measurement<std::vector<world::ComponentMass>>{"kg", Shape::mixture};
    } else if constexpr (quantity == Quantity::componentMass) {
        return Measurement<world::ComponentMass>{"kg", Shape::component};
    } else if constexpr (quantity == Quantity::internalEnergy) {
        return Measurement<double>{"J", Shape::scalar};
    } else if constexpr (quantity == Quantity::momentum) {
        return Measurement<world::Vector3Double>{"kg m/s", Shape::vector};
    } else if constexpr (quantity == Quantity::requestedMass) {
        return Measurement<double>{"kg", Shape::scalar};
    } else if constexpr (quantity == Quantity::localCoordinate) {
        return Measurement<interval::LocalCoordinate>{"1", Shape::coordinate};
    } else if constexpr (quantity == Quantity::intervalPosition) {
        return Measurement<interval::IntervalPosition>{"1", Shape::position};
    } else if constexpr (quantity == Quantity::change) {
        return Measurement<ChangeLocation<interval::IntervalPosition>>{"1", Shape::location};
    }
}
} // namespace derivean::simulation::graph
