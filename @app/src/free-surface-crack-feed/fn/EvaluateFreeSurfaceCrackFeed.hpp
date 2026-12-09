#pragma once

#include "crack-bridge-tension/schema/CrackBridgeTension.hpp"
#include "crack-feed/schema/CrackFeed.hpp"
#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"

#include <optional>

namespace derivean::application::freeSurfaceCrackFeed {

[[nodiscard]] std::optional<simulation::crackFeed::CrackFeed> evaluateFreeSurfaceCrackFeed(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double ageSeconds) noexcept;

[[nodiscard]] std::optional<simulation::crackBridgeTension::CrackBridgeTension> evaluateFreeSurfaceCrackFeedProof(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, const simulation::crackFeed::CrackFeed& feed) noexcept;

} // namespace derivean::application::freeSurfaceCrackFeed
