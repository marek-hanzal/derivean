#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::virtualTerrainTexturing::detail {

struct VirtualTerrainSurfaceMutationCursor {
    std::uint64_t bolideRevision = 0U;
    std::size_t bolideCount = 0U;
    std::uint64_t seismicRevision = 0U;
    std::size_t fissureCount = 0U;
    std::size_t rockfallCount = 0U;
    bool trackingBolideLedger = false;
    bool trackingSeismicLedger = false;
};

[[nodiscard]] inline glm::vec3 convertDirectionUnitToAnchorMeters(const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                                  const glm::dvec3& directionUnit) noexcept {
    const double radiusMeters = static_cast<double>(std::max(surfaceUniforms.eyeMetersAndRadius.w, 1.0f));
    const double projectedEast = glm::dot(directionUnit, glm::dvec3(surfaceUniforms.chartEastWorldAndReserved));
    const double projectedUp = glm::dot(directionUnit, glm::dvec3(surfaceUniforms.chartUpWorldAndReserved));
    const double projectedSouth = glm::dot(directionUnit, glm::dvec3(surfaceUniforms.chartSouthWorldAndReserved));
    return glm::vec3{
        static_cast<float>(projectedEast * radiusMeters),
        static_cast<float>((projectedUp - 1.0) * radiusMeters),
        static_cast<float>(projectedSouth * radiusMeters),
    };
}

template <typename RegionInvalidator, typename FullInvalidator>
inline void synchronizeLiveSurfaceLedgerInvalidations(VirtualTerrainSurfaceMutationCursor& cursor,
                                                      const world::PlanetSurfaceUniforms& surfaceUniforms,
                                                      const engine::surfaceExplorer::SurfaceRelief* relief,
                                                      RegionInvalidator&& invalidateRegion,
                                                      FullInvalidator&& invalidateAll) noexcept {
    const auto* cratersLedger = (relief != nullptr) ? relief->liveBolideCraters.get() : nullptr;
    if (cratersLedger == nullptr) {
        if (cursor.trackingBolideLedger) {
            invalidateAll();
        }
        cursor.trackingBolideLedger = false;
        cursor.bolideRevision = 0U;
        cursor.bolideCount = 0U;
    } else if (!cursor.trackingBolideLedger || cratersLedger->ledgerRevision != cursor.bolideRevision) {
        const std::size_t latestCount = cratersLedger->craters.size();
        if (cursor.trackingBolideLedger && latestCount > cursor.bolideCount) {
            for (std::size_t craterIndex = cursor.bolideCount; craterIndex < latestCount; ++craterIndex) {
                const auto& entry = cratersLedger->craters[craterIndex];
                const glm::dvec3 craterAxis{static_cast<double>(entry.crater.centerDirectionX),
                                            static_cast<double>(entry.crater.centerDirectionY),
                                            static_cast<double>(entry.crater.centerDirectionZ)};
                invalidateRegion(convertDirectionUnitToAnchorMeters(surfaceUniforms, craterAxis),
                                 static_cast<float>(entry.outerBoundingRadiusMeters) + 32.0f);
            }
        } else if (cursor.trackingBolideLedger) {
            invalidateAll();
        }
        cursor.trackingBolideLedger = true;
        cursor.bolideRevision = cratersLedger->ledgerRevision;
        cursor.bolideCount = latestCount;
    }

    const auto* seismicEdits = (relief != nullptr) ? relief->liveSeismicEdits.get() : nullptr;
    if (seismicEdits == nullptr) {
        if (cursor.trackingSeismicLedger) {
            invalidateAll();
        }
        cursor.trackingSeismicLedger = false;
        cursor.seismicRevision = 0U;
        cursor.fissureCount = 0U;
        cursor.rockfallCount = 0U;
        return;
    }
    if (!cursor.trackingSeismicLedger || seismicEdits->ledgerRevision != cursor.seismicRevision) {
        const std::size_t latestFissures = seismicEdits->fissures.size();
        const std::size_t latestRockfalls = seismicEdits->rockfallCarves.size();
        const bool appendedOnly = cursor.trackingSeismicLedger && latestFissures >= cursor.fissureCount &&
                                  latestRockfalls >= cursor.rockfallCount &&
                                  (latestFissures > cursor.fissureCount || latestRockfalls > cursor.rockfallCount);
        if (appendedOnly) {
            for (std::size_t fissureIndex = cursor.fissureCount; fissureIndex < latestFissures; ++fissureIndex) {
                const auto& fissure = seismicEdits->fissures[fissureIndex];
                invalidateRegion(convertDirectionUnitToAnchorMeters(surfaceUniforms, fissure.centerDirectionUnit),
                                 static_cast<float>(fissure.boundingRadiusMeters) + 24.0f);
            }
            for (std::size_t rockfallIndex = cursor.rockfallCount; rockfallIndex < latestRockfalls; ++rockfallIndex) {
                const auto& carve = seismicEdits->rockfallCarves[rockfallIndex];
                const glm::dvec3 carveAxis{carve.boundingCenterDirection.coordinateX,
                                           carve.boundingCenterDirection.coordinateY,
                                           carve.boundingCenterDirection.coordinateZ};
                invalidateRegion(convertDirectionUnitToAnchorMeters(surfaceUniforms, carveAxis),
                                 static_cast<float>(carve.boundingRadiusMeters) + 24.0f);
            }
        } else if (cursor.trackingSeismicLedger) {
            invalidateAll();
        }
        cursor.trackingSeismicLedger = true;
        cursor.seismicRevision = seismicEdits->ledgerRevision;
        cursor.fissureCount = latestFissures;
        cursor.rockfallCount = latestRockfalls;
    }
}

} // namespace derivean::render::virtualTerrainTexturing::detail
