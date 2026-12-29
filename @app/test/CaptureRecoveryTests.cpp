#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"

#include <algorithm>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

enum class Failure { None, Upload, GlyphTexture, VertexBuffer, IndexBuffer };

thread_local Failure pendingFailure = Failure::None;
thread_local int remainingAllocations = 0;
thread_local int observedGlyphTextureAllocations = 0;
thread_local int observedVertexBufferAllocations = 0;

bool interrupt(Failure operation) {
    if (pendingFailure == Failure::None) {
        if (operation == Failure::GlyphTexture) {
            ++observedGlyphTextureAllocations;
        } else if (operation == Failure::VertexBuffer) {
            ++observedVertexBufferAllocations;
        }
        return false;
    }
    if (pendingFailure != operation || --remainingAllocations > 0) {
        return false;
    }
    pendingFailure = Failure::None;
    SDL_SetError("Injected desktop resource failure");
    return true;
}

void* SDLCALL mapTransfer(SDL_GPUDevice* device, SDL_GPUTransferBuffer* transfer, bool cycle) {
    return interrupt(Failure::Upload) ? nullptr : SDL_MapGPUTransferBuffer(device, transfer, cycle);
}

SDL_GPUTexture* SDLCALL createTexture(SDL_GPUDevice* device, const SDL_GPUTextureCreateInfo* information) {
    return interrupt(Failure::GlyphTexture) ? nullptr : SDL_CreateGPUTexture(device, information);
}

SDL_GPUBuffer* SDLCALL createBuffer(SDL_GPUDevice* device, const SDL_GPUBufferCreateInfo* information) {
    const auto operation =
        information->usage == SDL_GPU_BUFFERUSAGE_VERTEX ? Failure::VertexBuffer : Failure::IndexBuffer;
    return interrupt(operation) ? nullptr : SDL_CreateGPUBuffer(device, information);
}

std::vector<std::uint8_t> capture(render::device::GraphicsDevice& graphics, Failure failure, int ordinal) {
    PresentedFrame frame;
    ui::DiagnosticHud desktop(
        {.mapTransferBuffer = mapTransfer, .createTexture = createTexture, .createBuffer = createBuffer});
    if (!desktop.initialize(graphics, 1440, 900, 1.0f, true, true)) {
        return {};
    }
    pendingFailure = failure;
    remainingAllocations = ordinal;
    if (failure != Failure::None) {
        const auto first = drawDesktop(graphics, desktop, &frame);
        if (pendingFailure != Failure::None || first != DesktopFrameResult::Retry || frame.identity() ||
            frame.download()) {
            std::fprintf(stderr, "Expected one failure and no published image (injected=%d, published=%d).\n",
                         pendingFailure == Failure::None, frame.identity().has_value());
            return {};
        }
    }
    if (drawDesktop(graphics, desktop, &frame) != DesktopFrameResult::Complete || !frame.identity() ||
        !frame.identity()->inspectorVisible) {
        return {};
    }
    const auto image = frame.download();
    if (!image || image->format != SDL_PIXELFORMAT_RGB24 || image->w != 1440 || image->h != 900) {
        return {};
    }
    std::vector<std::uint8_t> pixels;
    pixels.reserve(image->w * image->h * 3);
    for (int row = 0; row < image->h; ++row) {
        const auto* start = static_cast<const std::uint8_t*>(image->pixels) + row * image->pitch;
        pixels.insert(pixels.end(), start, start + image->w * 3);
    }
    return pixels;
}

} // namespace

bool verifyCaptureRecovery() {
    render::device::GraphicsDevice graphics;
    if (!graphics.initialize(nullptr)) {
        return false;
    }
    observedGlyphTextureAllocations = 0;
    observedVertexBufferAllocations = 0;
    const auto reference = capture(graphics, Failure::None, 0);
    if (reference.empty() || *std::max_element(reference.begin(), reference.end()) <= 128 ||
        observedGlyphTextureAllocations <= 0 || observedVertexBufferAllocations <= 0) {
        return false;
    }
    const auto check = [&](Failure failure, int ordinal, const char* name) {
        const bool matched = capture(graphics, failure, ordinal) == reference;
        std::printf("Capture after %s failure at %d matched complete control: %d\n", name, ordinal, matched);
        return matched;
    };
    const int glyphOrdinal = std::min(3, observedGlyphTextureAllocations);
    const int vertexOrdinal = std::min(8, observedVertexBufferAllocations);
    bool matched = check(Failure::Upload, 1, "transfer");
    matched &= check(Failure::GlyphTexture, glyphOrdinal, "glyph texture");
    matched &= check(Failure::VertexBuffer, vertexOrdinal, "vertex buffer");
    matched &= check(Failure::IndexBuffer, 1, "index buffer");
    return matched;
}

} // namespace derivean::application::test
