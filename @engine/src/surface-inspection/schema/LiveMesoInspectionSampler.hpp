#pragma once

#include "surface-inspection/schema/LiveMesoInspectionSample.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceInspection {

// Non-owning read-only hook into the live GPU Meso tile pool, bound by @terrain so @engine never depends on it.
// Chart callbacks take chart meters in the pool's active chart frame; direction callback projects any planet-fixed
// unit direction into the pool's active chart frame and must not mutate the pool.
struct LiveMesoInspectionSampler {
    const void* context = nullptr;
    bool (*sampleElevationDeltaMeters)(const void* context, double chartEastMeters, double chartSouthMeters,
                                       double& elevationDeltaMetersOut) noexcept = nullptr;
    bool (*sampleElevationDeltaAtDirectionMeters)(const void* context, glm::dvec3 unitDirection,
                                                  double& elevationDeltaMetersOut) noexcept = nullptr;
    bool (*inspectPoint)(const void* context, double chartEastMeters, double chartSouthMeters,
                         LiveMesoInspectionSample& sampleOut) = nullptr;

    [[nodiscard]] bool available() const noexcept {
        return context != nullptr && sampleElevationDeltaMeters != nullptr && inspectPoint != nullptr;
    }

    [[nodiscard]] bool directionElevationAvailable() const noexcept {
        return context != nullptr && sampleElevationDeltaAtDirectionMeters != nullptr;
    }
};

} // namespace derivean::engine::surfaceInspection
