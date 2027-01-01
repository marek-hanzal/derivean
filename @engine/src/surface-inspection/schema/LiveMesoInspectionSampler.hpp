#pragma once

#include "surface-inspection/schema/LiveMesoInspectionSample.hpp"

namespace derivean::engine::surfaceInspection {

// Non-owning read-only hook into the live GPU Meso tile pool, bound by @terrain so @engine never depends on it.
// Both callbacks take chart meters in the observer's SurfaceExplorer chart frame and must not mutate the pool.
struct LiveMesoInspectionSampler {
    const void* context = nullptr;
    bool (*sampleElevationDeltaMeters)(const void* context, double chartEastMeters, double chartSouthMeters,
                                       double& elevationDeltaMetersOut) noexcept = nullptr;
    bool (*inspectPoint)(const void* context, double chartEastMeters, double chartSouthMeters,
                         LiveMesoInspectionSample& sampleOut) = nullptr;

    [[nodiscard]] bool available() const noexcept {
        return context != nullptr && sampleElevationDeltaMeters != nullptr && inspectPoint != nullptr;
    }
};

} // namespace derivean::engine::surfaceInspection
