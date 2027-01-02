#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "slot-map/fn/SlotCapacityGrowth.hpp"

#include <cstring>
#include <limits>

namespace derivean::render::interfaceBackend {

Rml::TextureHandle InterfaceRenderBackend::LoadTexture(Rml::Vector2i& /*textureDimensions*/,
                                                       const Rml::String& /*sourcePath*/) {
    return 0;
}

Rml::TextureHandle InterfaceRenderBackend::GenerateTexture(Rml::Span<const Rml::byte> sourceBytes,
                                                           Rml::Vector2i sourceDimensions) {
    if (gpuDevice_ == nullptr || sourceDimensions.x <= 0 || sourceDimensions.y <= 0) {
        textureGenerationFailed_ = true;
        return 0;
    }
    const std::uint32_t widthPixels = static_cast<std::uint32_t>(sourceDimensions.x);
    const std::uint32_t heightPixels = static_cast<std::uint32_t>(sourceDimensions.y);
    const std::size_t sourceSize = static_cast<std::size_t>(widthPixels) * heightPixels * 4U;
    if (sourceBytes.size() < sourceSize || !canQueueUpload(sourceSize)) {
        textureGenerationFailed_ = true;
        return 0;
    }
    const auto byteCount = static_cast<std::uint32_t>(sourceSize);

    SDL_GPUTextureCreateInfo textureCreateDescription{};
    textureCreateDescription.type = SDL_GPU_TEXTURETYPE_2D;
    textureCreateDescription.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    textureCreateDescription.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureCreateDescription.width = widthPixels;
    textureCreateDescription.height = heightPixels;
    textureCreateDescription.layer_count_or_depth = 1;
    textureCreateDescription.num_levels = 1;
    textureCreateDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* texture = resources_.createTexture(gpuDevice_, &textureCreateDescription);
    if (texture == nullptr) {
        textureGenerationFailed_ = true;
        return 0;
    }

    const std::uint32_t textureOffset = static_cast<std::uint32_t>(pendingTextureBytes_.size());
    const std::size_t requiredTextureBytes = static_cast<std::size_t>(textureOffset) + byteCount;
    const std::size_t requiredUploadCount = pendingTextureUploads_.size() + 1U;
    CompiledGpuTextureHandle assignedHandle{};
    try {
        if (requiredTextureBytes > pendingTextureBytes_.capacity()) {
            pendingTextureBytes_.reserve(engine::slotMap::computeGeometricSlotCapacity(
                pendingTextureBytes_.capacity(), requiredTextureBytes, std::numeric_limits<std::uint32_t>::max()));
        }
        if (requiredUploadCount > pendingTextureUploads_.capacity()) {
            pendingTextureUploads_.reserve(engine::slotMap::computeGeometricSlotCapacity(
                pendingTextureUploads_.capacity(), requiredUploadCount, std::numeric_limits<std::size_t>::max()));
        }
        assignedHandle = textures_.emplace(CompiledGpuTexture{.texture = texture});
    } catch (...) {
        SDL_ReleaseGPUTexture(gpuDevice_, texture);
        throw;
    }
    pendingTextureBytes_.resize(requiredTextureBytes);
    std::memcpy(pendingTextureBytes_.data() + textureOffset, sourceBytes.data(), byteCount);
    pendingTextureUploads_.push_back(
        PendingTextureUpload{texture, assignedHandle, textureOffset, byteCount, widthPixels, heightPixels});
    return static_cast<Rml::TextureHandle>(assignedHandle.toPackedUnsigned64());
}

void InterfaceRenderBackend::ReleaseTexture(Rml::TextureHandle textureHandle) {
    const CompiledGpuTextureHandle slotHandle =
        CompiledGpuTextureHandle::fromPackedUnsigned64(static_cast<std::uint64_t>(textureHandle));
    const CompiledGpuTexture* texture = textures_.find(slotHandle);
    if (texture == nullptr) {
        return;
    }
    const std::size_t requiredDeferredCount = deferredReleaseTextures_.size() + 1U;
    if (requiredDeferredCount > deferredReleaseTextures_.capacity()) {
        deferredReleaseTextures_.reserve(engine::slotMap::computeGeometricSlotCapacity(
            deferredReleaseTextures_.capacity(), requiredDeferredCount, std::numeric_limits<std::size_t>::max()));
    }
    SDL_GPUTexture* rawTexture = texture->texture;
    static_cast<void>(textures_.erase(slotHandle));
    deferredReleaseTextures_.push_back(rawTexture);
}

} // namespace derivean::render::interfaceBackend
