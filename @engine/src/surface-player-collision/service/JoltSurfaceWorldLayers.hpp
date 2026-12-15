#pragma once

#include <Jolt/Jolt.h>
#include <Jolt/Physics/PhysicsSystem.h>

namespace derivean::engine::surfaceExplorer {

struct TerrainLayers final : JPH::BroadPhaseLayerInterface,
                             JPH::ObjectVsBroadPhaseLayerFilter,
                             JPH::ObjectLayerPairFilter {
    JPH::uint GetNumBroadPhaseLayers() const override {
        return 1;
    }

    JPH::BroadPhaseLayer GetBroadPhaseLayer(JPH::ObjectLayer) const override {
        return JPH::BroadPhaseLayer{0};
    }

    bool ShouldCollide(JPH::ObjectLayer, JPH::BroadPhaseLayer) const override {
        return true;
    }

    bool ShouldCollide(JPH::ObjectLayer, JPH::ObjectLayer) const override {
        return false;
    }
#if defined(JPH_EXTERNAL_PROFILE) || defined(JPH_PROFILE_ENABLED)
    const char* GetBroadPhaseLayerName(JPH::BroadPhaseLayer) const override {
        return "Surface";
    }
#endif
};

} // namespace derivean::engine::surfaceExplorer
