#pragma once

#include "crack-feed/schema/CrackFeed.hpp"
#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"

#include <optional>

namespace derivean::application::freeSurfaceCrackFeed {

[[nodiscard]] std::optional<simulation::crackFeed::CrackFeed> evaluateFreeSurfaceCrackFeed(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double ageSeconds) noexcept;

} // namespace derivean::application::freeSurfaceCrackFeed
