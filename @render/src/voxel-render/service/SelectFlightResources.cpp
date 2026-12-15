#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "voxel-render/fn/FlightCoverageAtlas.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-render/service/FlightResources.hpp"

namespace derivean::render {
bool FlightResources::select(const FlightResources& previous, const FlightTerrain& terrain,
                             const engine::camera::FlightView& view, unsigned width, unsigned height,
                             SDL_GPUTextureFormat format, ClippedRegions& clippedRegions) {
    auto& transfer = lastTransfer;
    std::unordered_map<const VoxelBuffers*, std::size_t> retainedCharges;
    const auto addNative = [&](const std::shared_ptr<const VoxelTerrain>& appearance) {
        if (!appearance || !faceCount(*appearance)) {
            return true;
        }
        const auto bytes = voxelStorageBytes(*appearance);
        if (!completeVoxelStorage(*appearance) || bytes > flightBudgetBytes - transfer.residentBytes ||
            nativeBuffers.size() == maximumFlightBuffers || nativeBuffers.contains(appearance)) {
            return SDL_SetError("Invalid, repeated or oversized native flight page");
        }
        transfer.residentBytes += bytes;
        if (const auto found = previous.nativeBuffers.find(appearance); found != previous.nativeBuffers.end()) {
            const auto& binding = found->second;
            nativeBuffers.emplace(appearance, binding);
            if (binding.sharedAllocationBytes) {
                retainedCharges[binding.buffers.get()] += bytes;
            }
            ++transfer.reusedPages;
            transfer.retainedBytes += bytes;
            return true;
        }
        nativeBuffers.try_emplace(appearance);
        transfer.uploadedBytes += bytes;
        ++transfer.uploadedPages;
        return true;
    };
    if (!addNative(terrain.native)) {
        return false;
    }
    for (const auto& page : terrain.pages) {
        if (!addNative(page.appearance)) {
            return false;
        }
    }
    // Every selected page is charged for its own atlas. Even after an idle wait the remaining
    // charges must cover all pinned faces, including the offsets of pages that have left the view.
    if (!retainedCharges.empty()) {
        for (auto& [appearance, binding] : nativeBuffers) {
            if (binding.sharedAllocationBytes &&
                retainedCharges.at(binding.buffers.get()) < binding.sharedAllocationBytes) {
                binding = {};
                const auto bytes = voxelStorageBytes(*appearance);
                transfer.retainedBytes -= bytes;
                transfer.uploadedBytes += bytes;
                --transfer.reusedPages;
                ++transfer.uploadedPages;
            }
        }
    }
    const bool native = !nativeBuffers.empty();
    if (native) {
        if (!fitsFlightAttachments(width, height, flightBudgetBytes - transfer.residentBytes)) {
            return SDL_SetError("Native flight depth exceeds the terrain budget");
        }
        const auto bytes = width * height * flightAttachmentBytesPerPixel;
        transfer.residentBytes += bytes;
        depthWidth = width;
        depthHeight = height;
        nearest = previous.nearest;
        if (previous.depth && previous.depthWidth == width && previous.depthHeight == height) {
            depth = previous.depth;
            interfaceTexture = previous.interfaceTexture;
            color = previous.color;
            transfer.retainedBytes += bytes;
        }
    }
    if (terrain.regions.size() > maximumFlightBuffers || transfer.residentBytes > flightBudgetBytes) {
        return SDL_SetError("Flight terrain exceeds the device budget");
    }
    previousView = previous.previousView;
    const bool sameView =
        previousView && previousView->eyeMeters == view.eyeMeters && previousView->forward == view.forward &&
        previousView->right == view.right && previousView->up == view.up &&
        previousView->tangentHalfVertical == view.tangentHalfVertical && previousView->viewport == view.viewport &&
        previousView->nearMeters == view.nearMeters && previousView->farMeters == view.farMeters;
    // Only a complete publication replaces the resident set. No age or camera key proves material equality.
    buffers.reserve(terrain.regions.size());
    for (const auto& region : terrain.regions) {
        if (!region || !region->source || region->triangles.empty() || buffers.contains(region)) {
            return SDL_SetError("Invalid flight terrain region");
        }
        const auto found = previous.buffers.find(region);
        const bool relative = sameView && found != previous.buffers.end()
                                  ? found->second.eyeRelative
                                  : requiresEyeCoordinates(view, *region->source);
        const auto remaining = (flightBudgetBytes - transfer.residentBytes) / sizeof(FlightTriangle);
        if (found != previous.buffers.end() && (sameView || (!relative && !found->second.eyeRelative))) {
            if (found->second.count > remaining) {
                return SDL_SetError("Flight terrain exceeds the device budget");
            }
            buffers.emplace(region, found->second);
            transfer.residentBytes += found->second.count * sizeof(FlightTriangle);
            transfer.retainedBytes += found->second.count * sizeof(FlightTriangle);
            ++transfer.reusedRegions;
            continue;
        }
        auto clipped = relative ? clipFlightRegion(view, *region) : std::vector<FlightTriangle>{};
        const auto& triangles = relative ? clipped : region->triangles;
        if (triangles.size() > remaining) {
            return SDL_SetError("Flight terrain exceeds the device budget");
        }
        FlightBuffer buffer{{}, static_cast<std::uint32_t>(triangles.size()), relative};
        if (!triangles.empty()) {
            const auto bytes = triangles.size() * sizeof(FlightTriangle);
            if (relative) {
                clippedRegions.emplace(region.get(), std::move(clipped));
            }
            transfer.uploadedBytes += bytes;
            transfer.residentBytes += bytes;
            ++transfer.uploadedRegions;
        }
        buffers.emplace(region, std::move(buffer));
    }
    transfer.releasedRegions = previous.buffers.size() - transfer.reusedRegions;
    if (!sameView) {
        previousView = std::make_shared<const engine::camera::FlightView>(view);
    }
    if (!selectFlightCoverageAtlas(atlas.emplace(), previous.atlas ? &*previous.atlas : nullptr,
                                   previous.publishedFootprint.get(), format, view, terrain, transfer,
                                   flightBudgetBytes - transfer.residentBytes)) {
        return false;
    }
    const auto& plan = atlas->plan;
    if (!plan.currentTiles.empty() || !plan.departedTiles.empty()) {
        // Copy only spatial support. Keeping a resource set or stale colors here would defeat retirement.
        preparedFootprint = std::make_unique<FlightCoveragePlan>();
        preparedFootprint->view = plan.view;
        preparedFootprint->currentTiles = plan.currentTiles;
        preparedFootprint->departedTiles = plan.departedTiles;
    }
    return true;
}
} // namespace derivean::render
