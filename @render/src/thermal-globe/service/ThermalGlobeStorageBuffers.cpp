#include "thermal-globe/service/ThermalGlobeStorageBuffers.hpp"

#include "thermal-globe/fn/PackGlobeVoronoiTopology.hpp"
#include "thermal-globe/fn/ResizableStorageBufferOperations.hpp"
#include "thermal-globe/fn/ResolveGlobeVisualUploadSpan.hpp"
#include "thermal-globe/schema/GlobeDelaunayTriangleRecord.hpp"
#include "thermal-globe/schema/GlobeHierarchyNodeRecord.hpp"
#include "thermal-globe/schema/GlobeVoronoiCellRecord.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <utility>

namespace derivean::render::world {

ThermalGlobeStorageBuffers::~ThermalGlobeStorageBuffers() {
    release();
}

void ThermalGlobeStorageBuffers::release() noexcept {
    globeTileAtlas_.release();
    if (graphicsDeviceHandle_ != nullptr) {
        for (ResizableStorageBuffer* slot :
             {&edgeOverlays_, &cellVisuals_, &hierarchyNodes_, &delaunayTriangles_, &cellTopology_}) {
            releaseResizableStorageBuffer(graphicsDeviceHandle_, *slot);
        }
        graphicsDeviceHandle_ = nullptr;
    }
    uploadedGrid_.reset();
    pendingGrid_.reset();
    rootHierarchyNodeIndices_ = {};
    pendingRootHierarchyNodeIndices_ = {};
    uploadedVisualRevision_ = 0U;
    uploadedBuildSerial_ = 0U;
    hasUploadedVisuals_ = false;
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
    exposureAdaptationState_ = {};
    hasExposureTimestamp_ = false;
}

bool ThermalGlobeStorageBuffers::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (graphicsDeviceHandle_ != nullptr) {
        return SDL_SetError("Thermal globe storage buffers are already initialized");
    }
    graphicsDeviceHandle_ = graphicsDevice.deviceHandle();
    if (graphicsDeviceHandle_ == nullptr) {
        return SDL_SetError("Thermal globe storage buffers require a graphics device");
    }

    const GlobeVoronoiCellRecord fallbackCell{};
    const GlobeDelaunayTriangleRecord fallbackTriangle{};
    const GlobeHierarchyNodeRecord fallbackNode{};
    const GlobeCellVisualRecord fallbackVisual{};
    const GlobeEdgeOverlayRecord fallbackEdge{};
    const InitialResizableStorageUpload initialUploads[5] = {
        {&cellTopology_, &fallbackCell, sizeof(fallbackCell)},
        {&delaunayTriangles_, &fallbackTriangle, sizeof(fallbackTriangle)},
        {&hierarchyNodes_, &fallbackNode, sizeof(fallbackNode)},
        {&cellVisuals_, &fallbackVisual, sizeof(fallbackVisual)},
        {&edgeOverlays_, &fallbackEdge, sizeof(fallbackEdge)},
    };
    if (!uploadInitialResizableStorageBuffers(graphicsDeviceHandle_, initialUploads) ||
        !globeTileAtlas_.initialize(graphicsDevice)) {
        release();
        return false;
    }
    return true;
}

bool ThermalGlobeStorageBuffers::prepareForMap(SDL_GPUCommandBuffer* commandBuffer, const PlanetSurfaceMap* regionalMap,
                                               engine::camera::OrbitalDiagnosticOverlayMode mapMode,
                                               engine::camera::VectorOverlayMode vectorOverlayMode,
                                               bool showEdgeOverlay,
                                               const GlobeTileSelectionRequest* tileSelectionRequest) {
    if (graphicsDeviceHandle_ == nullptr || commandBuffer == nullptr) {
        return false;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;

    const GlobeTileSelectionRequest fallbackSelection{};
    const bool tileAtlasNeedsUpload = globeTileAtlas_.stageFrameUpdates(
        regionalMap, tileSelectionRequest != nullptr ? *tileSelectionRequest : fallbackSelection);
    const bool hasVoronoiGrid =
        regionalMap != nullptr && regionalMap->grid != nullptr && regionalMap->grid->totalCellCount > 0U;
    const bool topologyChanged = hasVoronoiGrid && uploadedGrid_ != regionalMap->grid;
    const bool visualsChanged =
        hasVoronoiGrid && (topologyChanged || !hasUploadedVisuals_ || regionalMap->visualRevision == 0U ||
                           regionalMap->visualRevision != uploadedVisualRevision_ || regionalMap->buildSerial == 0U ||
                           regionalMap->buildSerial != uploadedBuildSerial_ || mapMode != uploadedMapMode_ ||
                           vectorOverlayMode != uploadedVectorOverlayMode_ || showEdgeOverlay != uploadedEdgeOverlay_);
    if (!topologyChanged && !visualsChanged && !tileAtlasNeedsUpload) {
        return true;
    }

    const auto stageTrackedUpload = [&](ResizableStorageBuffer& slot, const void* data, std::uint32_t bytes,
                                        bool invalidateGrid) {
        bool slotReallocated = false;
        const bool staged =
            stageResizableStorageBufferUpload(graphicsDeviceHandle_, slot, data, bytes, true, slotReallocated);
        if (slotReallocated) {
            if (invalidateGrid) {
                uploadedGrid_.reset();
            }
            hasUploadedVisuals_ = false;
        }
        return staged;
    };

    const auto abortPreparation = [&]() noexcept {
        globeTileAtlas_.finishSubmission(false);
        return false;
    };

    std::shared_ptr<const PackedGlobeVoronoiTopology> packedTopology;
    std::uint32_t cellTopologyBytes = 0U;
    std::uint32_t triangleBytes = 0U;
    std::uint32_t hierarchyBytes = 0U;
    if (topologyChanged) {
        packedTopology = regionalMap->packedTopology ? regionalMap->packedTopology
                                                     : acquirePackedGlobeVoronoiTopology(regionalMap->grid);
        if (!packedTopology || packedTopology->cells.empty() || packedTopology->triangles.empty() ||
            packedTopology->hierarchyNodes.empty()) {
            return abortPreparation();
        }
        cellTopologyBytes = static_cast<std::uint32_t>(packedTopology->cells.size() * sizeof(GlobeVoronoiCellRecord));
        triangleBytes =
            static_cast<std::uint32_t>(packedTopology->triangles.size() * sizeof(GlobeDelaunayTriangleRecord));
        hierarchyBytes =
            static_cast<std::uint32_t>(packedTopology->hierarchyNodes.size() * sizeof(GlobeHierarchyNodeRecord));
        if (!stageTrackedUpload(cellTopology_, packedTopology->cells.data(), cellTopologyBytes, true) ||
            !stageTrackedUpload(delaunayTriangles_, packedTopology->triangles.data(), triangleBytes, true) ||
            !stageTrackedUpload(hierarchyNodes_, packedTopology->hierarchyNodes.data(), hierarchyBytes, true)) {
            return abortPreparation();
        }
    }

    std::uint32_t cellVisualBytes = 0U;
    std::uint32_t edgeOverlayBytes = 0U;
    if (visualsChanged) {
        const auto visualUpload = resolveGlobeVisualUploadView(
            *regionalMap, mapMode, vectorOverlayMode, showEdgeOverlay, scratchCellVisuals_, scratchEdgeOverlays_);
        cellVisualBytes = static_cast<std::uint32_t>(visualUpload.cellVisuals.size() * sizeof(GlobeCellVisualRecord));
        edgeOverlayBytes =
            static_cast<std::uint32_t>(visualUpload.edgeOverlays.size() * sizeof(GlobeEdgeOverlayRecord));
        if (!stageTrackedUpload(cellVisuals_, visualUpload.cellVisuals.data(), cellVisualBytes, false) ||
            !stageTrackedUpload(edgeOverlays_, visualUpload.edgeOverlays.data(), edgeOverlayBytes, false)) {
            return abortPreparation();
        }
    }

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return abortPreparation();
    }
    if (topologyChanged) {
        recordResizableStorageBufferCopy(copyPass, cellTopology_, cellTopologyBytes, true);
        recordResizableStorageBufferCopy(copyPass, delaunayTriangles_, triangleBytes, true);
        recordResizableStorageBufferCopy(copyPass, hierarchyNodes_, hierarchyBytes, true);
    }
    if (visualsChanged) {
        recordResizableStorageBufferCopy(copyPass, cellVisuals_, cellVisualBytes, true);
        recordResizableStorageBufferCopy(copyPass, edgeOverlays_, edgeOverlayBytes, true);
    }
    if (tileAtlasNeedsUpload) {
        globeTileAtlas_.uploadReadyTiles(copyPass);
    }
    SDL_EndGPUCopyPass(copyPass);

    if (topologyChanged) {
        pendingGrid_ = regionalMap->grid;
        pendingRootHierarchyNodeIndices_ = packedTopology->rootHierarchyNodeIndices;
        hasPendingTopologyUpload_ = true;
    }
    if (visualsChanged) {
        pendingVisualRevision_ = regionalMap->visualRevision;
        pendingBuildSerial_ = regionalMap->buildSerial;
        pendingMapMode_ = mapMode;
        pendingVectorOverlayMode_ = vectorOverlayMode;
        pendingEdgeOverlay_ = showEdgeOverlay;
        hasPendingUpload_ = true;
    }
    return true;
}

void ThermalGlobeStorageBuffers::finishSubmission(bool wasSubmitted) noexcept {
    globeTileAtlas_.finishSubmission(wasSubmitted);
    if (wasSubmitted && hasPendingUpload_) {
        if (hasPendingTopologyUpload_) {
            uploadedGrid_ = std::move(pendingGrid_);
            rootHierarchyNodeIndices_ = pendingRootHierarchyNodeIndices_;
        }
        uploadedVisualRevision_ = pendingVisualRevision_;
        uploadedBuildSerial_ = pendingBuildSerial_;
        uploadedMapMode_ = pendingMapMode_;
        uploadedVectorOverlayMode_ = pendingVectorOverlayMode_;
        uploadedEdgeOverlay_ = pendingEdgeOverlay_;
        hasUploadedVisuals_ = true;
    }
    pendingGrid_.reset();
    hasPendingTopologyUpload_ = false;
    hasPendingUpload_ = false;
}

void ThermalGlobeStorageBuffers::bind(SDL_GPURenderPass* renderPass) const noexcept {
    SDL_GPUBuffer* const buffers[6] = {
        cellTopology_.buffer, delaunayTriangles_.buffer, hierarchyNodes_.buffer,
        cellVisuals_.buffer,  edgeOverlays_.buffer,      globeTileAtlas_.quadtreeNodeBuffer(),
    };
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, buffers, 6U);
}

void ThermalGlobeStorageBuffers::bindTileAtlasSamplers(SDL_GPURenderPass* renderPass) const noexcept {
    globeTileAtlas_.bindSamplers(renderPass);
}

bool ThermalGlobeStorageBuffers::isTileAtlasReady() const noexcept {
    return globeTileAtlas_.isReady();
}

bool ThermalGlobeStorageBuffers::hasPendingGlobeTiles() const noexcept {
    return globeTileAtlas_.hasPendingTiles();
}

void ThermalGlobeStorageBuffers::waitForPendingGlobeTiles() noexcept {
    globeTileAtlas_.waitForPendingTiles();
}

float ThermalGlobeStorageBuffers::resolveAdaptedOrbitalExposure(float targetExposureScale, std::uint64_t mapIdentity,
                                                                std::uint64_t visualRevision, bool flatMapEnabled,
                                                                bool daylightEnabled,
                                                                bool diagnosticOverlayActive) noexcept {
    constexpr double orbitalExposureTimeConstantSeconds = 0.28;
    const auto now = std::chrono::steady_clock::now();
    const bool modeSwitched = !hasExposureTimestamp_ || lastExposureFlatMapEnabled_ != flatMapEnabled ||
                              lastExposureDiagnosticOverlayActive_ != diagnosticOverlayActive;
    const double frameDeltaSeconds =
        modeSwitched ? 0.0 : std::chrono::duration<double>(now - lastExposureFrameTimestamp_).count();
    lastExposureFrameTimestamp_ = now;
    hasExposureTimestamp_ = true;
    lastExposureFlatMapEnabled_ = flatMapEnabled;
    lastExposureDiagnosticOverlayActive_ = diagnosticOverlayActive;
    return advanceAdaptedCameraExposureScale(exposureAdaptationState_, targetExposureScale, frameDeltaSeconds,
                                             mapIdentity, visualRevision, glm::dvec3{0.0}, daylightEnabled,
                                             orbitalExposureTimeConstantSeconds);
}

} // namespace derivean::render::world
