#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <cstring>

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
    pendingTextureBytes_.resize(textureOffset + byteCount);
    std::memcpy(pendingTextureBytes_.data() + textureOffset, sourceBytes.data(), byteCount);
    const Rml::TextureHandle assignedHandle = nextTextureHandle_++;
    pendingTextureUploads_.push_back(
        PendingTextureUpload{texture, assignedHandle, textureOffset, byteCount, widthPixels, heightPixels});
    textures_[assignedHandle] = CompiledGpuTexture{texture};
    return assignedHandle;
}

void InterfaceRenderBackend::ReleaseTexture(Rml::TextureHandle textureHandle) {
    const auto textureIterator = textures_.find(textureHandle);
    if (textureIterator == textures_.end()) {
        return;
    }
    deferredReleaseTextures_.push_back(textureIterator->second.texture);
    textures_.erase(textureIterator);
}

} // namespace derivean::render::interfaceBackend
