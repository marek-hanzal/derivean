#pragma once

#include "seismic-mechanics/schema/LiveSeismicSystem.hpp"
#include "surface-bolides/schema/ActiveSurfaceBolideState.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstdint>
#include <memory>
#include <optional>

namespace derivean::application {

struct PlanetLiveHazardSession {
    std::unique_ptr<engine::surfaceBolides::LiveSurfaceBolideSystem> liveBolideSystem;
    std::unique_ptr<engine::seismicMechanics::LiveSeismicSystem> liveSeismicSystem;
    std::uint64_t cachedBolideForecastRunIdentity = 0U;
    std::uint64_t cachedBolideForecastMatterRevision = 0U;
    engine::surfaceBolides::ExactBolideTimestamp cachedBolideForecastTimestamp{};
    std::optional<engine::surfaceBolides::UpcomingBolideForecast> cachedUpcomingBolide;
};

} // namespace derivean::application
