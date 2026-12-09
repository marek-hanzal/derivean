#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "crack-feed/schema/CrackFeed.hpp"
#include "crack-feed/schema/CrackFeedGeometry.hpp"

#include <optional>

namespace derivean::simulation::crackFeed {

// The finite feed includes the pre-wetted inlet. Time is measured from the instant its cold walls are exposed.
[[nodiscard]] std::optional<CrackFeed> evaluateCrackFeed(const CrackFeedGeometry& geometry, double feedKilograms,
    double ageSeconds, const conductiveLayerColumn::ConductiveColumnProperties& properties) noexcept;

} // namespace derivean::simulation::crackFeed
