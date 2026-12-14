#pragma once
#include "planet-view/schema/Layer.hpp"
#include "planet-view/schema/Source.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

namespace derivean::engine::planetView {
[[nodiscard]] std::expected<void, std::string> validateSource(const Source& source);

[[nodiscard]] inline bool requiresAcceleration(Layer layer) {
    return layer == Layer::pressureAcceleration || layer == Layer::gravityAcceleration ||
           layer == Layer::resultantAcceleration;
}

[[nodiscard]] inline world::Vector3Double resultantAcceleration(
    const simulation::motion::MotionAcceleration& acceleration) {
    return world::addVectors(acceleration.pressureMetersPerSecondSquared, acceleration.gravityMetersPerSecondSquared);
}

[[nodiscard]] double pointValue(const Source& source, std::size_t point, Layer layer);
} // namespace derivean::engine::planetView
