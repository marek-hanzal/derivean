#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "thermal-globe/fn/ResizableStorageBufferOperations.hpp"
#include "world-grid/constant/Resolution.hpp"

#include <algorithm>
#include <glm/vec4.hpp>
#include <utility>

namespace derivean::render::world {

ThermalGlobeStorageBuffers::~ThermalGlobeStorageBuffers() {
    release();
}

void ThermalGlobeStorageBuffers::release() noexcept {
    if (graphicsDeviceHandle_ != nullptr) {
        releaseResizableStorageBuffer(graphicsDeviceHandle_, cellVisuals_);
        graphicsDeviceHandle_ = nullptr;
    }
    uploadedGrid_.reset();
    uploadedInventory_.reset();
    uploadedHydrostaticProfile_.reset();
    uploadedMantleFlow_.reset();
    pendingGrid_.reset();
    pendingInventory_.reset();
    pendingHydrostaticProfile_.reset();
    pendingMantleFlow_.reset();
}

bool ThermalGlobeStorageBuffers::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (graphicsDeviceHandle_ != nullptr) {
        return SDL_SetError("Thermal globe storage buffers are already initialized");
    }
    graphicsDeviceHandle_ = graphicsDevice.deviceHandle();
    if (graphicsDeviceHandle_ == nullptr) {
        return SDL_SetError("Thermal globe storage buffers require a graphics device");
    }

    // A reference sphere still needs a bound fragment buffer before any layer is selected.
    const glm::vec4 fallbackVisual{};
    if (!stageResizableStorageBufferUpload(graphicsDeviceHandle_, cellVisuals_, {&fallbackVisual, 1}, {}, false)) {
        release();
        return false;
    }

    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDeviceHandle_);
    auto* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        release();
        return false;
    }
    recordResizableStorageBufferCopy(copyPass, cellVisuals_, sizeof(fallbackVisual), false);
    SDL_EndGPUCopyPass(copyPass);
    if (!SDL_SubmitGPUCommandBuffer(commandBuffer)) {
        release();
        return false;
    }
    return true;
}

bool ThermalGlobeStorageBuffers::prepareForMap(SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceMap* regionalMap,
                                               engine::camera::OrbitalDiagnosticOverlayMode mapMode) {
    if (graphicsDeviceHandle_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    pendingGrid_.reset();
    if (regionalMap == nullptr || regionalMap->grid == nullptr || regionalMap->grid->totalCellCount == 0U) {
        return true;
    }
    const auto& grid = *regionalMap->grid;
    if (grid.panelWidth == 0U || grid.totalCellCount != ::derivean::world::surfaceCellCount(grid.panelWidth)) {
        return SDL_SetError("Invalid cubed-sphere grid dimensions");
    }
    using Mode = engine::camera::OrbitalDiagnosticOverlayMode;
    const auto& height = regionalMap->surfaceHeight;
    const bool displaced = height.minimum != 0. || height.maximum != 0.;
    if ((regionalMap->inventory || displaced) && !selectPlanetSurfaceMapLayer(*regionalMap, Mode::SurfaceHeight)) {
        return SDL_SetError("The displaced globe requires one height per cell");
    }
    const auto* layer = selectPlanetSurfaceMapLayer(*regionalMap, mapMode);
    if (mapMode == Mode::NaturalSurface) {
        if (!displaced) {
            return true;
        }
        layer = selectPlanetSurfaceMapLayer(*regionalMap, Mode::SurfaceHeight);
    }
    if (layer == nullptr) {
        return SDL_SetError("The selected globe layer must cover the entire grid");
    }
    if (uploadedGrid_ == regionalMap->grid && regionalMap->visualRevision != 0U &&
        uploadedVisualRevision_ == regionalMap->visualRevision && uploadedMapMode_ == mapMode &&
        (!isMantleLayer(mapMode) || uploadedMantleFlow_.lock() == regionalMap->mantleFlow) &&
        (!requiresHydrostaticProfile(mapMode) ||
         uploadedHydrostaticProfile_.lock() == regionalMap->hydrostaticProfile) &&
        uploadedInventory_.lock() == regionalMap->inventory &&
        (!usesVolumeDepth(mapMode) || uploadedVolumeDepthMeters_ == regionalMap->volumeDepthMeters)) {
        return true;
    }

    // Recording a copy can cycle the destination before submission. A cancelled
    // command must invalidate even the previously committed cache key.
    uploadedGrid_.reset();
    static_assert(sizeof(glm::vec4) == 16U);
    std::span<const double> heightsMeters;
    if (displaced) {
        heightsMeters = height.values;
    }
    const auto colorBytes =
        static_cast<std::uint32_t>(std::max(layer->colors.size(), heightsMeters.size()) * sizeof(glm::vec4));
    if (!stageResizableStorageBufferUpload(graphicsDeviceHandle_, cellVisuals_, layer->colors, heightsMeters, true)) {
        return false;
    }
    auto* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    recordResizableStorageBufferCopy(copyPass, cellVisuals_, colorBytes, true);
    SDL_EndGPUCopyPass(copyPass);
    pendingGrid_ = regionalMap->grid;
    pendingInventory_ = regionalMap->inventory;
    pendingHydrostaticProfile_ = regionalMap->hydrostaticProfile;
    pendingMantleFlow_ = regionalMap->mantleFlow;
    pendingVisualRevision_ = regionalMap->visualRevision;
    pendingVolumeDepthMeters_ = regionalMap->volumeDepthMeters;
    pendingMapMode_ = mapMode;
    return true;
}

void ThermalGlobeStorageBuffers::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && pendingGrid_) {
        uploadedGrid_ = std::move(pendingGrid_);
        uploadedInventory_ = std::move(pendingInventory_);
        uploadedHydrostaticProfile_ = std::move(pendingHydrostaticProfile_);
        uploadedMantleFlow_ = std::move(pendingMantleFlow_);
        uploadedVisualRevision_ = pendingVisualRevision_;
        uploadedVolumeDepthMeters_ = pendingVolumeDepthMeters_;
        uploadedMapMode_ = pendingMapMode_;
    }
    pendingGrid_.reset();
}

void ThermalGlobeStorageBuffers::bind(SDL_GPURenderPass* renderPass) const noexcept {
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &cellVisuals_.buffer, 1U);
}

} // namespace derivean::render::world
