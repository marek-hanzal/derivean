#pragma once

#include "magma-contact/schema/MagmaContact.hpp"
#include "magma-transport/schema/MagmaFeed.hpp"
#include "magma-transport/schema/MagmaPath.hpp"

#include <optional>

namespace derivean::simulation::planet {

// collectingArea covers the whole cell or all competing footprints if larger.
// No posting until the source shares have been rounded and checked together.
[[nodiscard]] std::optional<MagmaPath> traceMagma(const MagmaFeed& feed, const MagmaContact& contact,
                                                  world::MagmaAmount assigned = {});
[[nodiscard]] double magmaFootprintSquareMeters(const MagmaContact& contact);

} // namespace derivean::simulation::planet
