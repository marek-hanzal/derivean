#pragma once
#include "motion-accuracy-contact/schema/MixedContact.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <expected>
#include <stop_token>
#include <string>
#include <vector>

namespace derivean::simulation::motion::accuracy {
[[nodiscard]] std::expected<std::vector<MixedContact>, std::string> mixedContacts(const world::MatterView& matter,
                                                                                  std::stop_token cancellation);
} // namespace derivean::simulation::motion::accuracy
