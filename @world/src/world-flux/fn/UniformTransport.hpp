#pragma once

#include "world-balance/schema/MaterialBalance.hpp"
#include "world-flux/schema/StockEdge.hpp"

#include <span>
#include <vector>

namespace derivean::world {

// One material and recipe with a common energy reference. The caller supplies unique
// edges (first < second) in settlement order and mass counts already limited by donor.
// Positive counts travel from first to second. The optional record uses this orientation
// for all channels, including negative energy or momentum. Only opening stock can
// leave. An empty balance has all channels zero. A malformed edge, overdraft or
// count overflow leaves both outputs untouched. They must be distinct from each
// other, but the result may replace the opening vector.
[[nodiscard]] bool transportUniformStocks(std::span<const StockEdge> edges,
                                          std::span<const QuantityCount> signedMassCounts,
                                          std::span<const MaterialBalance> opening,
                                          std::vector<MaterialBalance>& result,
                                          std::vector<MaterialBalance>* transferred = nullptr);

} // namespace derivean::world
