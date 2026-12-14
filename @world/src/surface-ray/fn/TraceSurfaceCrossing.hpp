#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "surface-ray/schema/RayLimit.hpp"
#include "surface-ray/schema/SurfaceTraceCrossing.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <expected>
#include <string>

namespace derivean::world {
[[nodiscard]] std::expected<SurfaceTraceCrossing, std::string> traceSurfaceCrossing(const MaterialFields& fields,
                                                                                    SurfaceCrossing crossing,
                                                                                    const RayLimit& limit,
                                                                                    Vector3Double origin,
                                                                                    Vector3Double direction);
} // namespace derivean::world
