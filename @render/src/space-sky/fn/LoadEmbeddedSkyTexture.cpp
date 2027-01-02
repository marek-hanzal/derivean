#include "space-sky/fn/LoadEmbeddedSkyTexture.hpp"

#include "resource/fn/EmbeddedResources.hpp"
#include "string-identifier/fn/DebugStringIdentifierRegistry.hpp"

#include <algorithm>
#include <memory>
#include <string>
#include <webp/decode.h>

namespace derivean::render::world {

SDL_GPUTexture* loadEmbeddedSkyTexture(const device::GraphicsDevice& graphicsDevice,
                                       engine::stringIdentifier::CompileTimeStringIdentifier resourcePath,
                                       int maximumWidthPixels, std::size_t* allocatedByteCountOut) {
    static_cast<void>(engine::stringIdentifier::registerDebugStringIdentifier(resourcePath));
    const auto resource = findEmbeddedRenderResourceByIdentifier(resourcePath.identifier);
    WebPDecoderConfig configuration{};
    if (resource.isEmpty() || !WebPInitDecoderConfig(&configuration) ||
        WebPGetFeatures(resource.dataPointer, resource.byteCount, &configuration.input) != VP8_STATUS_OK) {
        const std::string identifierText =
            engine::stringIdentifier::formatDebugStringIdentifier(resourcePath.identifier);
        SDL_SetError("Invalid embedded WebP sky texture: %s", identifierText.c_str());
        return nullptr;
    }
    const std::unique_ptr<WebPDecBuffer, decltype(&WebPFreeDecBuffer)> pixels(&configuration.output, WebPFreeDecBuffer);
    if (configuration.input.width > maximumWidthPixels) {
        configuration.options.use_scaling = 1;
        configuration.options.scaled_width = maximumWidthPixels;
        configuration.options.scaled_height =
            std::max(1, configuration.input.height * maximumWidthPixels / configuration.input.width);
    }
    configuration.output.colorspace = MODE_RGBA;
    if (WebPDecode(resource.dataPointer, resource.byteCount, &configuration) != VP8_STATUS_OK) {
        const std::string identifierText =
            engine::stringIdentifier::formatDebugStringIdentifier(resourcePath.identifier);
        SDL_SetError("Could not decode embedded sky texture: %s", identifierText.c_str());
        return nullptr;
    }
    SDL_GPUTexture* texture = graphicsDevice.createTextureRgba8(
        pixels->u.RGBA.rgba, static_cast<std::uint32_t>(pixels->width), static_cast<std::uint32_t>(pixels->height));
    if (texture != nullptr && allocatedByteCountOut != nullptr) {
        *allocatedByteCountOut =
            static_cast<std::size_t>(pixels->width) * static_cast<std::size_t>(pixels->height) * 4ULL;
    }
    return texture;
}

} // namespace derivean::render::world
