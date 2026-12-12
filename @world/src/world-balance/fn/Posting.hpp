#pragma once

#include "world-material/schema/MaterialInventory.hpp"

#include <optional>

namespace derivean::world {

// Accounting primitive for a private candidate. The caller supplies accepted quantities
// in the common reference frame. Only arithmetic and availability are resolved here.
// A mass transfer always requires full precision and leaves independent flux tails alone.
// Only mass-free fluxes can release multiples of 2^withheldBits per channel.
// The caller must resolve provenance and competing requests before publication.
[[nodiscard]] std::optional<MaterialBalance> postBalance(MaterialInventory& inventory, const TransferRoute& route,
                                                         const MaterialBalance& request, unsigned withheldBits = 0);

} // namespace derivean::world
