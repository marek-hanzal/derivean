#pragma once
#include "matter/schema/MaterialFields.hpp"
#include "planet-interval/schema/EndpointBalance.hpp"
#include <optional>

namespace derivean::engine::planetInterval {
// Compare two validated homogeneous material columns. Returns no reading when their endpoint
// balance cannot be represented. This observation never participates in physical acceptance.
[[nodiscard]] std::optional<EndpointBalance> compareMaterialEndpoints(const world::MaterialFields& before,
                                                                       const world::MaterialFields& after) noexcept;
} // namespace derivean::engine::planetInterval
