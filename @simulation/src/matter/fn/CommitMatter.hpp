#pragma once

#include "matter/fn/MaterialFields.hpp"

#include <expected>
#include <string>

namespace derivean::simulation {

// Commits a validated Voronoi-column material inventory with a monotonically increasing revision.
[[nodiscard]] std::expected<void, std::string> commitMatter(world::MatterView& current,
                                                            world::MaterialFields candidate);

} // namespace derivean::simulation
