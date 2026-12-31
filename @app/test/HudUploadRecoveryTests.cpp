#include "GpuContractTests.hpp"
#include "OffscreenGpuReadbackTarget.hpp"

#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <RmlUi/Core/Matrix4.h>
#include <RmlUi/Core/Vertex.h>
#include <SDL3/SDL_gpu.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <optional>

namespace derivean::application::test {
namespace {

using Color = std::array<std::uint8_t, 4>;
constexpr Color blue{0, 0, 255, 255};
constexpr Color red{255, 0, 0, 255};
constexpr Color green{0, 255, 0, 255};
constexpr Color yellow{255, 255, 0, 255};
constexpr std::uint32_t tileWidthPixels = 16U;
constexpr std::uint32_t tileHeightPixels = 16U;
constexpr std::uint32_t targetWidthPixels = 5U * tileWidthPixels;
constexpr std::uint32_t targetHeightPixels = tileHeightPixels;
using PixelSamples = std::array<Color, 5>;

thread_local bool failNextMap = false;

void* SDLCALL mapUploadTransferBuffer(SDL_GPUDevice* device, SDL_GPUTransferBuffer* transferBuffer, bool cycle) {
    if (failNextMap) {
        failNextMap = false;
        SDL_SetError("Injected HUD upload map failure");
        return nullptr;
    }
    return SDL_MapGPUTransferBuffer(device, transferBuffer, cycle);
}

Rml::CompiledGeometryHandle compileTile(render::interfaceBackend::InterfaceRenderBackend& backend) {
    const Rml::ColourbPremultiplied white{255, 255, 255, 255};
    const std::array<Rml::Vertex, 4> vertices{{
        {{0.0f, 0.0f}, white, {0.0f, 0.0f}},
        {{tileWidthPixels, 0.0f}, white, {1.0f, 0.0f}},
        {{tileWidthPixels, tileHeightPixels}, white, {1.0f, 1.0f}},
        {{0.0f, tileHeightPixels}, white, {0.0f, 1.0f}},
    }};
    constexpr std::array indices{0, 1, 2, 0, 2, 3};
    return backend.CompileGeometry({vertices.data(), vertices.size()}, {indices.data(), indices.size()});
}

std::optional<PixelSamples> submitAndReadPixels(SDL_GPUCommandBuffer* commandBuffer,
                                                const OffscreenGpuReadbackTarget& readbackTarget,
                                                render::interfaceBackend::InterfaceRenderBackend& backend) {
    if (!readbackTarget.recordDownload(commandBuffer)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        backend.finishFrameSubmission(false);
        return std::nullopt;
    }
    bool wasSubmitted = false;
    const bool completed = readbackTarget.submitAndWait(commandBuffer, nullptr, &wasSubmitted);
    backend.finishFrameSubmission(wasSubmitted);
    if (!completed) {
        return std::nullopt;
    }
    const auto* pixels = readbackTarget.mapPixels();
    if (pixels == nullptr) {
        return std::nullopt;
    }
    PixelSamples samples{};
    for (std::uint32_t sampleIndex = 0U; sampleIndex < samples.size(); ++sampleIndex) {
        samples[sampleIndex] = readbackTarget.readRgba(pixels, tileWidthPixels * sampleIndex + tileWidthPixels / 2U,
                                                       targetHeightPixels / 2U);
    }
    readbackTarget.unmapPixels();
    return samples;
}

bool matchPixels(const std::optional<PixelSamples>& actual, const PixelSamples& expected, const char* phase) {
    if (!actual) {
        std::fprintf(stderr, "[test-273] %s: readback failed (%s)\n", phase, SDL_GetError());
        return false;
    }
    for (std::size_t sampleIndex = 0U; sampleIndex < expected.size(); ++sampleIndex) {
        const auto& pixel = (*actual)[sampleIndex];
        if (pixel != expected[sampleIndex]) {
            std::fprintf(stderr, "[test-273] %s: tile %zu was (%u,%u,%u,%u), expected (%u,%u,%u,%u)\n", phase,
                         sampleIndex, pixel[0], pixel[1], pixel[2], pixel[3], expected[sampleIndex][0],
                         expected[sampleIndex][1], expected[sampleIndex][2], expected[sampleIndex][3]);
            return false;
        }
    }
    return true;
}

} // namespace

bool verifyHudUploadRecovery(const render::device::GraphicsDevice& graphicsDevice) {
    auto* device = graphicsDevice.deviceHandle();
    OffscreenGpuReadbackTarget readbackTarget;
    render::interfaceBackend::InterfaceRenderBackend backend({.mapTransferBuffer = mapUploadTransferBuffer});
    if (!readbackTarget.initialize(graphicsDevice, targetWidthPixels, targetHeightPixels) ||
        !backend.initialize(graphicsDevice)) {
        return false;
    }

    const auto beginFrame = [&]() -> SDL_GPUCommandBuffer* {
        auto* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return nullptr;
        }
        SDL_GPUColorTargetInfo clearTarget{};
        clearTarget.texture = readbackTarget.colorTexture();
        clearTarget.clear_color = {0.0f, 0.0f, 1.0f, 1.0f};
        clearTarget.load_op = SDL_GPU_LOADOP_CLEAR;
        clearTarget.store_op = SDL_GPU_STOREOP_STORE;
        auto* renderPass = SDL_BeginGPURenderPass(commandBuffer, &clearTarget, 1U, nullptr);
        if (renderPass == nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
            return nullptr;
        }
        SDL_EndGPURenderPass(renderPass);
        backend.beginFrameRecording(targetWidthPixels, targetHeightPixels);
        return commandBuffer;
    };
    const auto readFrame = [&](SDL_GPUCommandBuffer* commandBuffer) {
        backend.uploadAndDrawFrame(commandBuffer, readbackTarget.colorTexture());
        return submitAndReadPixels(commandBuffer, readbackTarget, backend);
    };
    const auto generate = [&](const Color& color) {
        return backend.GenerateTexture({color.data(), color.size()}, {1, 1});
    };
    const auto paint = [&](auto geometry, auto texture, unsigned tile) {
        backend.RenderGeometry(geometry, {static_cast<float>(tile * tileWidthPixels), 0.0f}, texture);
    };

    const auto residentGeometry = compileTile(backend);
    const auto residentRed = generate(red);
    auto* commandBuffer = beginFrame();
    if (commandBuffer == nullptr || residentGeometry == 0 || residentRed == 0) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        return false;
    }
    paint(residentGeometry, residentRed, 0);
    if (!matchPixels(readFrame(commandBuffer), {red, blue, blue, blue, blue}, "resident control")) {
        return false;
    }

    commandBuffer = beginFrame();
    if (commandBuffer == nullptr) {
        return false;
    }
    // Shift the top right about the tile's bottom edge. At the sampled row the tile covers its neighbor's center.
    const auto shear = Rml::Matrix4f::FromRows({1.0f, -2.0f, 0.0f, 2.0f * tileHeightPixels}, {0.0f, 1.0f, 0.0f, 0.0f},
                                               {0.0f, 0.0f, 1.0f, 0.0f}, {0.0f, 0.0f, 0.0f, 1.0f});
    backend.SetTransform(&shear);
    paint(residentGeometry, residentRed, 1);
    backend.SetTransform(nullptr);
    paint(residentGeometry, residentRed, 3);
    if (!matchPixels(readFrame(commandBuffer), {blue, blue, red, red, blue}, "per-draw shear and transform reset")) {
        return false;
    }

    // Create discarded resources before the survivors so retry must keep the survivors' byte ranges intact.
    const auto releasedGeometry = compileTile(backend);
    const auto releasedTexture = generate(yellow);
    const auto newGeometry = compileTile(backend);
    const auto newGreen = generate(green);
    commandBuffer = beginFrame();
    if (commandBuffer == nullptr || releasedGeometry == 0 || releasedTexture == 0 || newGeometry == 0 ||
        newGreen == 0) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        return false;
    }
    paint(residentGeometry, residentRed, 0);
    paint(residentGeometry, newGreen, 1);
    paint(newGeometry, residentRed, 2);
    paint(releasedGeometry, releasedTexture, 3);
    backend.ReleaseGeometry(releasedGeometry);
    backend.ReleaseTexture(releasedTexture);
    failNextMap = true;
    const auto failedFrame = readFrame(commandBuffer);
    if (failNextMap || !matchPixels(failedFrame, {red, blue, blue, blue, blue}, "failed map")) {
        failNextMap = false;
        return false;
    }

    const auto newYellow = generate(yellow);
    commandBuffer = beginFrame();
    if (commandBuffer == nullptr || newYellow == 0) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        return false;
    }
    paint(residentGeometry, newGreen, 1);
    paint(newGeometry, residentRed, 2);
    backend.uploadAndDrawFrame(commandBuffer, readbackTarget.colorTexture());
    const bool cancelled = SDL_CancelGPUCommandBuffer(commandBuffer);
    backend.finishFrameSubmission(false);
    if (!cancelled) {
        return false;
    }

    commandBuffer = beginFrame();
    if (commandBuffer == nullptr) {
        return false;
    }
    paint(residentGeometry, residentRed, 0);
    paint(residentGeometry, newGreen, 1);
    paint(newGeometry, residentRed, 2);
    paint(releasedGeometry, residentRed, 3);
    paint(residentGeometry, releasedTexture, 3);
    paint(residentGeometry, newYellow, 4);
    if (!matchPixels(readFrame(commandBuffer), {red, green, red, blue, yellow}, "retry with original handles")) {
        return false;
    }

    commandBuffer = beginFrame();
    if (commandBuffer == nullptr) {
        return false;
    }
    paint(newGeometry, newGreen, 1);
    backend.ReleaseGeometry(newGeometry);
    backend.ReleaseTexture(newGreen);
    const bool passed =
        matchPixels(readFrame(commandBuffer), {blue, green, blue, blue, blue}, "release after recording");
    std::printf("[test-273] Resident draw, transform, same-handle retry, cancelled upload and deferred release: %s\n",
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace derivean::application::test
