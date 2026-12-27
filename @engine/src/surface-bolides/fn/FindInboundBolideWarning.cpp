#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/fn/InternalLiveSurfaceBolideHelpers.hpp"

#include "surface-bolides/constant/SurfaceBolideConstants.hpp"

namespace derivean::engine::surfaceBolides {

std::optional<ActiveInboundBolideWarning> findNearbyInboundBolideWarning(
    const LiveSurfaceBolideSystem& system, const glm::dvec3& observerDirectionUnit) noexcept {
    std::optional<ActiveInboundBolideWarning> nearest;
    for (const auto& bolide : system.incomingBolides) {
        if (bolide.impacted) {
            continue;
        }
        const double remainingSeconds =
            bolideTimestampDifferenceSeconds(bolide.forecast.impactTimestamp, system.currentTimestamp);
        if (remainingSeconds <= 0.0 || remainingSeconds > localBolideHudWarningSeconds) {
            continue;
        }
        const double surfaceDistanceMeters = detail::computeSurfaceDistanceMeters(
            observerDirectionUnit, bolide.forecast.impactDirectionUnit, system.planetRadiusMeters);
        if (surfaceDistanceMeters > localBolideHudWarningRangeMeters) {
            continue;
        }
        if (!nearest || remainingSeconds < nearest->remainingSeconds) {
            nearest = ActiveInboundBolideWarning{
                .forecast = bolide.forecast,
                .remainingSeconds = remainingSeconds,
                .surfaceDistanceMeters = surfaceDistanceMeters,
            };
        }
    }
    return nearest;
}

} // namespace derivean::engine::surfaceBolides
