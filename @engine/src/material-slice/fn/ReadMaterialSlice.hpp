#pragma once

#include "material-slice/schema/VolumeReading.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <optional>
#include <vector>

namespace derivean::engine {

// Invalid depths return an empty slice. Storage failures propagate without publishing a partial slice.
[[nodiscard]] std::vector<VolumeReading> readMaterialSlice(const world::MaterialInventory& inventory,
                                                           double depthMeters,
                                                           std::optional<double> pressurePascals = std::nullopt);

} // namespace derivean::engine
