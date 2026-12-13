#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermal-globe/schema/ResizableStorageBuffer.hpp"

#include <SDL3/SDL_gpu.h>
#include <cstdint>
#include <memory>

namespace derivean::render::world {

// Upload cache state commits only when finishSubmission(true) confirms GPU command submission.
class ThermalGlobeStorageBuffers {
  public:
    ThermalGlobeStorageBuffers() = default;
    ~ThermalGlobeStorageBuffers();

    ThermalGlobeStorageBuffers(const ThermalGlobeStorageBuffers&) = delete;
    ThermalGlobeStorageBuffers& operator=(const ThermalGlobeStorageBuffers&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;

    [[nodiscard]] bool prepareForMap(SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceMap* regionalMap,
                                     engine::camera::OrbitalDiagnosticOverlayMode mapMode);

    void finishSubmission(bool wasSubmitted) noexcept;
    void bind(SDL_GPURenderPass* renderPass) const noexcept;

  private:
    SDL_GPUDevice* graphicsDeviceHandle_ = nullptr;
    ResizableStorageBuffer cellVisuals_{};

    std::shared_ptr<const ::derivean::world::WorldGrid> uploadedGrid_;
    std::weak_ptr<const ::derivean::world::MaterialInventory> uploadedInventory_;
    std::weak_ptr<const simulation::planet::HydrostaticProfile> uploadedHydrostaticProfile_;
    std::weak_ptr<const simulation::planet::MantleFlow> uploadedMantleFlow_;
    std::weak_ptr<const simulation::planet::FaultSurvey> uploadedFaultSurvey_;
    double uploadedVolumeDepthMeters_ = 0.0;
    std::uint64_t uploadedVisualRevision_ = 0U;
    engine::camera::OrbitalDiagnosticOverlayMode uploadedMapMode_ =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;

    std::shared_ptr<const ::derivean::world::WorldGrid> pendingGrid_;
    std::weak_ptr<const ::derivean::world::MaterialInventory> pendingInventory_;
    std::weak_ptr<const simulation::planet::HydrostaticProfile> pendingHydrostaticProfile_;
    std::weak_ptr<const simulation::planet::MantleFlow> pendingMantleFlow_;
    std::weak_ptr<const simulation::planet::FaultSurvey> pendingFaultSurvey_;
    double pendingVolumeDepthMeters_ = 0.0;
    std::uint64_t pendingVisualRevision_ = 0U;
    engine::camera::OrbitalDiagnosticOverlayMode pendingMapMode_ =
        engine::camera::OrbitalDiagnosticOverlayMode::NaturalSurface;
};

} // namespace derivean::render::world
