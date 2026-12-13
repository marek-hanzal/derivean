#pragma once

namespace derivean::world {

struct Vector3Double {
    double coordinateX = 0.0;
    double coordinateY = 0.0;
    double coordinateZ = 0.0;

    bool operator==(const Vector3Double&) const = default;
};

} // namespace derivean::world
