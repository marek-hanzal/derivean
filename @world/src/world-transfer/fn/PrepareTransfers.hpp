#pragma once
#include "world-material/schema/MaterialInventory.hpp"
#include "world-transfer/schema/TransferInterval.hpp"
#include <functional>
#include <span>

namespace derivean::world {

// Specific change of gravitational potential (J/kg), defined by the physical
// caller. The surface writer checks the start revision again before publication.
using PotentialChange = std::function<std::optional<double>(Vector3Double, Vector3Double)>;
[[nodiscard]] std::optional<MaterialInventory> prepareTransfers(const MaterialInventory& confirmed,
                                                                std::span<const TransferInterval> intervals,
                                                                const PotentialChange& potentialChange,
                                                                const std::function<bool()>& cancelled = {});
} // namespace derivean::world
