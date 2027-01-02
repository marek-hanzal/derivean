#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "virtual-shadow-maps/schema/VirtualShadowMapUniforms.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::virtualShadowMaps::detail {

struct VirtualShadowLedgerTrackingState {
    std::uint64_t lastBolideLedgerRevision = 0U;
    std::size_t lastBolideCraterCount = 0U;
    std::uint64_t lastSeismicLedgerRevision = 0U;
    std::size_t lastSeismicFissureCount = 0U;
    std::size_t lastSeismicRockfallCount = 0U;
    bool hasTrackedBolideLedger = false;
    bool hasTrackedSeismicLedger = false;
};

[[nodiscard]] inline glm::vec3 projectWorldDirectionToAnchorMeters(const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                                   const glm::dvec3& worldDirectionUnit) noexcept {
    const double planetRadiusMeters = static_cast<double>(std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f));
    const glm::dvec3 eastAxis(surfaceUniforms.chartEastWorldAndReserved);
    const glm::dvec3 upAxis(surfaceUniforms.chartUpWorldAndReserved);
    const glm::dvec3 southAxis(surfaceUniforms.chartSouthWorldAndReserved);
    const double localEast = glm::dot(worldDirectionUnit, eastAxis);
    const double localUp = glm::dot(worldDirectionUnit, upAxis);
    const double localSouth = glm::dot(worldDirectionUnit, southAxis);
    return glm::vec3{
        static_cast<float>(localEast * planetRadiusMeters),
        static_cast<float>((localUp - 1.0) * planetRadiusMeters),
        static_cast<float>(localSouth * planetRadiusMeters),
    };
}

template <typename InvalidateRegionCallback, typename InvalidateAllCallback>
inline void trackVirtualShadowLiveSurfaceMutations(VirtualShadowLedgerTrackingState& tracking,
                                                   const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                   const engine::surfaceExplorer::SurfaceRelief* relief,
                                                   InvalidateRegionCallback&& invalidateRegion,
                                                   InvalidateAllCallback&& invalidateAll) noexcept {
    const auto* bolideLedger = (relief != nullptr) ? relief->liveBolideCraters.get() : nullptr;
    if (bolideLedger == nullptr) {
        if (tracking.hasTrackedBolideLedger) {
            invalidateAll();
        }
        tracking.hasTrackedBolideLedger = false;
        tracking.lastBolideLedgerRevision = 0U;
        tracking.lastBolideCraterCount = 0U;
    } else if (!tracking.hasTrackedBolideLedger || bolideLedger->ledgerRevision != tracking.lastBolideLedgerRevision) {
        const std::size_t currentCount = bolideLedger->craters.size();
        if (tracking.hasTrackedBolideLedger && currentCount >= tracking.lastBolideCraterCount) {
            for (std::size_t index = tracking.lastBolideCraterCount; index < currentCount; ++index) {
                const auto& edit = bolideLedger->craters[index];
                const glm::dvec3 centerDirection{static_cast<double>(edit.crater.centerDirectionX),
                                                 static_cast<double>(edit.crater.centerDirectionY),
                                                 static_cast<double>(edit.crater.centerDirectionZ)};
                invalidateRegion(projectWorldDirectionToAnchorMeters(surfaceUniforms, centerDirection),
                                 static_cast<float>(edit.outerBoundingRadiusMeters) + 32.0f);
            }
            if (currentCount == tracking.lastBolideCraterCount) {
                invalidateAll();
            }
        } else if (tracking.hasTrackedBolideLedger) {
            invalidateAll();
        }
        tracking.hasTrackedBolideLedger = true;
        tracking.lastBolideLedgerRevision = bolideLedger->ledgerRevision;
        tracking.lastBolideCraterCount = currentCount;
    }

    const auto* seismicLedger = (relief != nullptr) ? relief->liveSeismicEdits.get() : nullptr;
    if (seismicLedger == nullptr) {
        if (tracking.hasTrackedSeismicLedger) {
            invalidateAll();
        }
        tracking.hasTrackedSeismicLedger = false;
        tracking.lastSeismicLedgerRevision = 0U;
        tracking.lastSeismicFissureCount = 0U;
        tracking.lastSeismicRockfallCount = 0U;
    } else if (!tracking.hasTrackedSeismicLedger ||
               seismicLedger->ledgerRevision != tracking.lastSeismicLedgerRevision) {
        const std::size_t fissureCount = seismicLedger->fissures.size();
        const std::size_t rockfallCount = seismicLedger->rockfallCarves.size();
        if (tracking.hasTrackedSeismicLedger && fissureCount >= tracking.lastSeismicFissureCount &&
            rockfallCount >= tracking.lastSeismicRockfallCount) {
            for (std::size_t index = tracking.lastSeismicFissureCount; index < fissureCount; ++index) {
                const auto& fissure = seismicLedger->fissures[index];
                invalidateRegion(projectWorldDirectionToAnchorMeters(surfaceUniforms, fissure.centerDirectionUnit),
                                 static_cast<float>(fissure.boundingRadiusMeters) + 24.0f);
            }
            for (std::size_t index = tracking.lastSeismicRockfallCount; index < rockfallCount; ++index) {
                const auto& rockfall = seismicLedger->rockfallCarves[index];
                const glm::dvec3 centerDirection{rockfall.boundingCenterDirection.coordinateX,
                                                 rockfall.boundingCenterDirection.coordinateY,
                                                 rockfall.boundingCenterDirection.coordinateZ};
                invalidateRegion(projectWorldDirectionToAnchorMeters(surfaceUniforms, centerDirection),
                                 static_cast<float>(rockfall.boundingRadiusMeters) + 24.0f);
            }
            if (fissureCount == tracking.lastSeismicFissureCount &&
                rockfallCount == tracking.lastSeismicRockfallCount) {
                invalidateAll();
            }
        } else if (tracking.hasTrackedSeismicLedger) {
            invalidateAll();
        }
        tracking.hasTrackedSeismicLedger = true;
        tracking.lastSeismicLedgerRevision = seismicLedger->ledgerRevision;
        tracking.lastSeismicFissureCount = fissureCount;
        tracking.lastSeismicRockfallCount = rockfallCount;
    }
}

} // namespace derivean::render::virtualShadowMaps::detail
