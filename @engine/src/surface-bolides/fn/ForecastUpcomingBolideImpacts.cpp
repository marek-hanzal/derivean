#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"

#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/fn/ImpactCraterScaling.hpp"
#include "frame-arena/fn/ArenaScratchContainers.hpp"
#include "frame-arena/service/ScopedFrameArenaCheckpoint.hpp"
#include "frame-arena/service/ThreadLocalFrameArena.hpp"
#include "surface-bolides/fn/InternalBolideForecastHelpers.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <tuple>
#include <utility>

namespace derivean::engine::surfaceBolides {

std::vector<UpcomingBolideForecast> forecastUpcomingBolideImpacts(const BolideForecastQuery& query) {
    using namespace simulation::crustalImpacts;

    std::vector<UpcomingBolideForecast> forecasts;
    if (query.maximumForecastCount == 0U || !(query.lookaheadDurationSeconds > 0.0) ||
        !(query.planetRadiusMeters > 0.0) || !std::isfinite(query.lookaheadDurationSeconds)) {
        return forecasts;
    }

    const std::uint64_t effectiveSeed = canonicalizeBombardmentSeed(query.planetSeed);
    const ExactBolideTimestamp clampedBegin =
        query.startTimestamp.wholeSeconds < 0 ? ExactBolideTimestamp{0, 0.0} : query.startTimestamp;
    const double maximumHorizonSeconds =
        std::min(query.lookaheadDurationSeconds, localBolideMaximumForecastSearchDays * 86'400.0);
    const ExactBolideTimestamp clampedEnd = advanceBolideTimestamp(clampedBegin, maximumHorizonSeconds);
    const double safeEscape = std::max(query.escapeVelocityMetersPerSecond, 0.0);
    const double escapeSpeedSquared = safeEscape * safeEscape;
    const std::uint64_t firstBucketIndex =
        static_cast<std::uint64_t>(clampedBegin.wholeSeconds) / detail::localBucketWidthWholeSeconds;

    const core::Vector3Double normalizedObserver =
        query.filterByObserverRange ? core::normalizeVector(query.observerDirectionUnit) : core::Vector3Double{};
    const double minimumObserverDot =
        query.filterByObserverRange
            ? std::cos(std::clamp(query.maximumObserverSurfaceRangeMeters / std::max(query.planetRadiusMeters, 1.0),
                                  0.0, std::numbers::pi))
            : -2.0;
    const auto passesObserverSpatialFilter = [&](const ExactBolideTimestamp& eventTimestamp,
                                                 const PhysicalBolideImpactEvent& event,
                                                 bool isMacroStreamEvent) noexcept -> bool {
        if (!query.filterByObserverRange) {
            return true;
        }
        if (core::computeDotProduct(normalizedObserver, event.impactDirectionUnit) >= minimumObserverDot) {
            return true;
        }
        return query.forcedWatchEventIdentifier != 0U &&
               computeBolideEventIdentifier(effectiveSeed, eventTimestamp, event, isMacroStreamEvent) ==
                   query.forcedWatchEventIdentifier;
    };

    frameArena::LinearBumpArena& scratchArena = frameArena::acquireCurrentThreadScratchArena();
    const frameArena::ScopedFrameArenaCheckpoint scratchCheckpoint{scratchArena};
    auto localEvents =
        frameArena::makeArenaVector<LocalBolideArrivalEvent>(scratchArena, query.maximumForecastCount * 2U);
    ExactBolideTimestamp effectiveMacroSearchEnd = clampedEnd;

    for (std::uint64_t bucketIndex = firstBucketIndex;; ++bucketIndex) {
        const ExactBolideTimestamp bucketStartTimestamp{
            static_cast<std::int64_t>(bucketIndex * detail::localBucketWidthWholeSeconds), 0.0};
        if (!(bucketStartTimestamp < clampedEnd)) {
            break;
        }
        const std::size_t previousCount = localEvents.size();
        detail::generateLocalBolideBucket(effectiveSeed, bucketIndex, clampedBegin, clampedEnd,
                                          query.planetRadiusMeters, escapeSpeedSquared, query.speciesCatalog,
                                          localEvents);
        if (query.filterByObserverRange && localEvents.size() > previousCount) {
            auto writeCursor = localEvents.begin() + static_cast<std::ptrdiff_t>(previousCount);
            for (auto readCursor = writeCursor; readCursor != localEvents.end(); ++readCursor) {
                if (passesObserverSpatialFilter(readCursor->impactTimestamp, readCursor->impactEvent, false)) {
                    if (writeCursor != readCursor) {
                        *writeCursor = *readCursor;
                    }
                    ++writeCursor;
                }
            }
            localEvents.erase(writeCursor, localEvents.end());
        }
        if (localEvents.size() >= query.maximumForecastCount) {
            const ExactBolideTimestamp bucketEndTimestamp{
                static_cast<std::int64_t>((bucketIndex + 1ULL) * detail::localBucketWidthWholeSeconds), 0.0};
            effectiveMacroSearchEnd = bucketEndTimestamp < clampedEnd ? bucketEndTimestamp : clampedEnd;
            break;
        }
    }

    const auto macroEvents = clampedBegin < effectiveMacroSearchEnd
                                 ? generateBolideImpactStreamInExactWindow(
                                       effectiveSeed, clampedBegin.wholeSeconds, clampedBegin.fractionalSeconds,
                                       effectiveMacroSearchEnd.wholeSeconds, effectiveMacroSearchEnd.fractionalSeconds,
                                       query.planetRadiusMeters, safeEscape, query.speciesCatalog)
                                 : std::vector<PhysicalBolideImpactEvent>{};

    forecasts.reserve(localEvents.size() + macroEvents.size());
    for (const auto& entry : localEvents) {
        forecasts.push_back(detail::buildForecastFromEvent(query, entry.impactTimestamp, entry.impactEvent, false));
    }
    for (const auto& event : macroEvents) {
        const ExactBolideTimestamp macroTimestamp{event.impactWholeSeconds, event.impactFractionalSeconds};
        if (!passesObserverSpatialFilter(macroTimestamp, event, true)) {
            continue;
        }
        forecasts.push_back(detail::buildForecastFromEvent(query, macroTimestamp, event, true));
    }

    std::ranges::sort(forecasts, [](const UpcomingBolideForecast& left, const UpcomingBolideForecast& right) noexcept {
        return std::tie(left.impactTimestamp, left.eventIdentifier) <
               std::tie(right.impactTimestamp, right.eventIdentifier);
    });
    if (forecasts.size() > query.maximumForecastCount) {
        forecasts.resize(query.maximumForecastCount);
    }
    return forecasts;
}

} // namespace derivean::engine::surfaceBolides
