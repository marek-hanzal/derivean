#pragma once

#include "surface-inspection/schema/LiveMesoInspectionSampler.hpp"

#include <functional>
#include <glm/vec3.hpp>
#include <mutex>
#include <utility>

namespace derivean::engine::surfaceExplorer {

// Thread-safe lifetime-managed bridge exposing the live GPU Meso tile pool's harvested 64x64 elevation delta to CPU
// flight, landing, support reconciliation, collision tile, and aim-teleport queries without dangling if a SurfaceRelief
// snapshot outlives render resource teardown.
struct LiveMesoElevationChannel {
    mutable std::mutex providerMutex{};
    std::function<surfaceInspection::LiveMesoInspectionSampler()> samplerProvider{};

    void setSamplerProvider(std::function<surfaceInspection::LiveMesoInspectionSampler()> provider) noexcept {
        std::scoped_lock lock(providerMutex);
        samplerProvider = std::move(provider);
    }

    [[nodiscard]] surfaceInspection::LiveMesoInspectionSampler acquireSampler() const noexcept {
        try {
            std::scoped_lock lock(providerMutex);
            if (!samplerProvider) {
                return {};
            }
            return samplerProvider();
        } catch (...) {
            return {};
        }
    }

    [[nodiscard]] bool sampleElevationDeltaAtDirectionMeters(const glm::dvec3& unitDirection,
                                                             double& elevationDeltaMetersOut) const noexcept {
        const surfaceInspection::LiveMesoInspectionSampler sampler = acquireSampler();
        if (!sampler.directionElevationAvailable()) {
            return false;
        }
        return sampler.sampleElevationDeltaAtDirectionMeters(sampler.context, unitDirection, elevationDeltaMetersOut);
    }
};

} // namespace derivean::engine::surfaceExplorer
