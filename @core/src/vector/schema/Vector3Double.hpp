#pragma once

namespace derivean::core {

struct Vector3Double {
    double coordinateX = 0.0;
    double coordinateY = 0.0;
    double coordinateZ = 0.0;

    bool operator==(const Vector3Double&) const = default;
};

} // namespace derivean::core
