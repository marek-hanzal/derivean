#pragma once
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter/schema/MaterialFields.hpp"
#include <cstdint>
#include <optional>

namespace derivean::world {
// Requires a valid index in the committed fields and a point without gradients.
// Returns a sample only if binary64 operations can round the exact quotients directly.
[[nodiscard]] std::optional<MaterialFieldSample> sampleUniformMaterialField(const MaterialFields& fields,
                                                                            std::uint32_t point);
} // namespace derivean::world
