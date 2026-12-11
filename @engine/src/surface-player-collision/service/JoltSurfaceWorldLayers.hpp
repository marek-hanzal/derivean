#pragma once

#include <Jolt/Core/Factory.h>
#include <Jolt/Physics/PhysicsSystem.h>
#include <Jolt/RegisterTypes.h>

namespace derivean::engine::surfaceExplorer {

class JoltLibrary {
  public:
    JoltLibrary() {
        JPH::RegisterDefaultAllocator();
        JPH::Factory::sInstance = &factory_;
        JPH::RegisterTypes();
    }

    ~JoltLibrary() {
        JPH::UnregisterTypes();
        JPH::Factory::sInstance = nullptr;
    }

    JoltLibrary(const JoltLibrary&) = delete;
    JoltLibrary& operator=(const JoltLibrary&) = delete;
    JoltLibrary(JoltLibrary&&) = delete;
    JoltLibrary& operator=(JoltLibrary&&) = delete;

  private:
    JPH::Factory factory_;
};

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
