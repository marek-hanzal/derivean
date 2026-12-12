#pragma once
#include "world-frame/schema/MaterialFrame.hpp"
#include "world-frame/schema/Quaternion.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include <optional>

namespace derivean::world {

[[nodiscard]] std::optional<Quaternion> unitRotation(Quaternion rotation);
[[nodiscard]] MaterialFrame bodyFrame(Vector3Double originMeters, Quaternion unit);

inline Vector3Double localVector(const MaterialFrame& frame, Vector3Double value) {
    return {computeDotProduct(frame.axes[0], value), computeDotProduct(frame.axes[1], value),
            computeDotProduct(frame.axes[2], value)};
}

inline Vector3Double planetVector(const MaterialFrame& frame, Vector3Double value) {
    return addVectors(
        scaleVector(frame.axes[0], value.coordinateX),
        addVectors(scaleVector(frame.axes[1], value.coordinateY), scaleVector(frame.axes[2], value.coordinateZ)));
}

inline Vector3Double localPosition(const MaterialFrame& frame, Vector3Double point) {
    return localVector(frame, subtractVectors(point, frame.originMeters));
}

inline Vector3Double planetPosition(const MaterialFrame& frame, Vector3Double point) {
    return addVectors(frame.originMeters, planetVector(frame, point));
}

inline MetricCube localCube(const MaterialFrame& frame, MetricCube cube) {
    cube.centerMeters = localPosition(frame, cube.centerMeters);
    for (auto& axis : cube.axes) {
        axis = localVector(frame, axis);
    }
    return cube;
}

inline MetricCube planetCube(const MaterialFrame& frame, MetricCube cube) {
    cube.centerMeters = planetPosition(frame, cube.centerMeters);
    for (auto& axis : cube.axes) {
        axis = planetVector(frame, axis);
    }
    return cube;
}
} // namespace derivean::world
