#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct PackedAlbedoCache {
    glm::vec3 lastAlbedo{-1.0f, -1.0f, -1.0f};
    float lastPacked = 0.0f;

    [[nodiscard]] inline float pack(glm::vec3 albedo) noexcept {
        if (albedo == lastAlbedo) {
            return lastPacked;
        }
        lastAlbedo = albedo;
        lastPacked = packSurfaceMatteAlbedoToSafeFloat(albedo);
        return lastPacked;
    }
};

void projectDynamicFlowCellTemplateOntoLocalFlow(const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                                 DynamicFlowCellTemplate& templateInOut,
                                                 bool& hasAnyBlendedCell) noexcept;

[[nodiscard]] DynamicFlowCellTemplate buildDynamicFlowCellTemplate(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, glm::dvec3 surfaceDirection,
    double baseElevationMeters, float baseTemperatureKelvin, glm::vec3 baseMatteAlbedoRgb,
    bool& hasAnyBlendedCell) noexcept;

[[nodiscard]] SampledSurfaceCell evaluateDynamicFlowCell(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, const DynamicFlowCellTemplate& cellTemplate,
    const SampledSurfaceCell& baseCell, PackedAlbedoCache& albedoCache,
    double* continuousElevationMetersOut = nullptr) noexcept;

[[nodiscard]] float evaluateDynamicFlowCornerElevationMeters(
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const DynamicFlowCellTemplate& cornerTemplate) noexcept;

} // namespace derivean::render::world
