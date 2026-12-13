#pragma once
#include "magma/schema/MagmaOcean.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include <optional>

namespace derivean::simulation::magma {

// Isotropic motion about a fixed centre. All contacting stocks advance together.
[[nodiscard]] bool advanceInserts(world::MaterialInventory& inventory, const MagmaOcean& ocean, double seconds,
                                  double* recoilWorkJoules = nullptr);

// Signed outward speed relative to the insert centre. Background stock has no insert face.
[[nodiscard]] std::optional<double> insertFaceSpeedMetersPerSecond(const world::MaterialInventory& inventory,
                                                                   const MagmaOcean& ocean,
                                                                   const world::PortionAddress& address);
} // namespace derivean::simulation::magma
