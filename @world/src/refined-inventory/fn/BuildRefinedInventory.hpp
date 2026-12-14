#pragma once
#include "matter/schema/MaterialFields.hpp"
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>

namespace derivean::world {
// Children are admissible, in pairs for each selected owner, with unchanged component and gradient keys.
[[nodiscard]] std::shared_ptr<const MaterialFields> buildRefinedInventory(const MaterialFields& source,
                                                                          std::span<const std::uint32_t> owners,
                                                                          const MaterialFields& children);

// Count the initialized bytes copied by the flat inventory clone.
[[nodiscard]] std::size_t fieldPayloadBytes(const MaterialFields& fields);
} // namespace derivean::world
