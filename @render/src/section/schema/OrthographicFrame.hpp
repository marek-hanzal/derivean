#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::render {
// Rows of the linear transform from metre offsets to SDL clip coordinates.
struct OrthographicFrame {
    world::Vector3Double towardCamera;
    world::Vector3Double horizontal;
    world::Vector3Double vertical;
    world::Vector3Double depth;
};
} // namespace derivean::render
