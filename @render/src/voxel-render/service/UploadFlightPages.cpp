#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/service/FlightResources.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"
#include <map>
#include <new>
#include <span>
#include <string_view>

namespace derivean::render {
bool FlightResources::uploadPages(SDL_GPUDevice* device, SDL_GPUCopyPass* copies) try {
    // Match width and every channel, including the owners and connected lists at the back.
    // The validated byte count and width determine height. The keys borrow immutable page storage.
    using Atlas = std::pair<std::uint32_t, std::string_view>;
    std::map<Atlas, std::vector<NativeBuffers::value_type*>> groups;
    for (auto& page : nativeBuffers) {
        const auto& [appearance, binding] = page;
        if (!binding.buffers && !appearance->pageFaces.empty()) {
            const auto bytes = std::as_bytes(std::span(appearance->materialTexels));
            groups[{appearance->materialTextureWidth, {reinterpret_cast<const char*>(bytes.data()), bytes.size()}}]
                .push_back(&page);
        }
    }
    for (const auto& [atlas, pages] : groups) {
        // Keep small changes independently replaceable. Sixteen separate uploads already cost
        // about 10 ms at the measured near-surface rate on the Windows flight route.
        if (pages.size() < 16) {
            continue;
        }
        const auto& first = *pages.front()->first;
        auto combined = std::make_shared<VoxelTerrain>();
        combined->materialTextureWidth = first.materialTextureWidth;
        combined->materialTextureHeight = first.materialTextureHeight;
        combined->materialTexels = first.materialTexels;
        std::size_t words = 0;
        for (const auto* page : pages) {
            words += page->first->pageFaces.size();
        }
        // Selection already charged all face bytes and one atlas per page against the flight limit.
        combined->pageFaces.reserve(words);
        auto buffers = std::make_shared<VoxelBuffers>();
        const auto bytes = words * sizeof(std::uint32_t) + atlas.second.size();
        for (auto* page : pages) {
            const auto offset = static_cast<std::uint32_t>(combined->pageFaces.size() * sizeof(std::uint32_t));
            page->second = {buffers, offset, bytes};
            combined->pageFaces.append_range(page->first->pageFaces);
        }
        if (!buffers->update(device, combined, copies)) {
            return false;
        }
        lastTransfer.uploadedBytes -= (pages.size() - 1) * atlas.second.size();
    }
    for (auto& [appearance, binding] : nativeBuffers) {
        if (!binding.buffers) {
            auto uploaded = std::make_shared<VoxelBuffers>();
            if (!uploaded->update(device, appearance, copies)) {
                return false;
            }
            binding.buffers = std::move(uploaded);
        }
    }
    return true;
} catch (const std::bad_alloc&) {
    return SDL_SetError("Unable to stage the flight page upload");
}
} // namespace derivean::render
