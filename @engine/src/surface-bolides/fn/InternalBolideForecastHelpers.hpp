#pragma once

#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-bolides/schema/UpcomingBolideForecast.hpp"

#include <cstdint>

namespace derivean::engine::surfaceBolides::detail {

inline constexpr std::uint64_t localBucketWidthWholeSeconds = 600ULL;

void generateLocalBolideBucket(std::uint64_t effectiveSeed, std::uint64_t bucketIndex,
                               const ExactBolideTimestamp& clampedBegin, const ExactBolideTimestamp& clampedEnd,
                               double planetRadiusMeters, double escapeSpeedSquared,
                               const simulation::crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
                               frameArena::ArenaVector<LocalBolideArrivalEvent>& eventsOut);

[[nodiscard]] UpcomingBolideForecast buildForecastFromEvent(
    const BolideForecastQuery& query, const ExactBolideTimestamp& impactTimestamp,
    const simulation::crustalImpacts::PhysicalBolideImpactEvent& event, bool isMacroStreamEvent);

} // namespace derivean::engine::surfaceBolides::detail
