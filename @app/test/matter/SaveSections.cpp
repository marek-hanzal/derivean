#include "SectionReport.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "section/fn/ProjectSection.hpp"
#include "ui/service/InterfaceFileBackend.hpp"
#include "ui/service/InterfaceRenderBackend.hpp"
#include "ui/service/InterfaceSystemBackend.hpp"

#include <RmlUi/Core/Context.h>
#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Vertex.h>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {
namespace {

constexpr int widthPixels = 1440;
constexpr int heightPixels = 900;
constexpr std::array colors{SDL_FColor{101.0f / 255, 203.0f / 255, 189.0f / 255, 1},
                            SDL_FColor{1, 179.0f / 255, 90.0f / 255, 1}};

bool drawSection(ui::InterfaceRenderBackend& backend, const world::SectionReading& reading, SDL_FRect viewport) {
    const auto triangles = render::projectSection(reading, viewport, colors);
    if (!triangles) {
        std::fprintf(stderr, "%s\n", triangles.error().c_str());
        return false;
    }
    if (triangles->empty()) {
        return true;
    }
    std::vector<Rml::Vertex> vertices;
    std::vector<int> indices;
    const auto channel = [](float value) {
        return static_cast<Rml::byte>(std::lround(255 * value));
    };
    for (const auto& vertex : *triangles) {
        const auto color = vertex.color;
        vertices.push_back(
            {{vertex.position.x, vertex.position.y}, {channel(color.r), channel(color.g), channel(color.b), 255}, {}});
        indices.push_back(static_cast<int>(indices.size()));
    }
    const auto geometry = backend.CompileGeometry({vertices.data(), vertices.size()}, {indices.data(), indices.size()});
    if (!geometry) {
        return false;
    }
    backend.RenderGeometry(geometry, {}, 0);
    backend.ReleaseGeometry(geometry);
    return true;
}

// Independent interior witnesses, away from triangle edges. The two
// fixtures have the same front and mid-plane profiles. Allow one channel step for UNORM conversion.
bool checkWitnessPixels(SDL_Surface* pixels, bool includeBand) {
    const auto matches = [&](int column, int row, int red, int green, int blue) {
        Uint8 actualRed = 0, actualGreen = 0, actualBlue = 0, alpha = 0;
        if (!SDL_ReadSurfacePixel(pixels, column, row, &actualRed, &actualGreen, &actualBlue, &alpha) ||
            std::abs(int(actualRed) - red) > 1 || std::abs(int(actualGreen) - green) > 1 ||
            std::abs(int(actualBlue) - blue) > 1) {
            std::fprintf(stderr, "Section pixel (%d,%d) was (%u,%u,%u), expected (%d,%d,%d) within one channel unit.\n",
                         column, row, actualRed, actualGreen, actualBlue, red, green, blue);
            return false;
        }
        return true;
    };
    return matches(189, 274, 132, 198, 169) && matches(189, 436, 12, 16, 21) && matches(189, 625, 132, 198, 169) &&
           (!includeBand ||
            (matches(654, 577, 255, 179, 90) && matches(1273, 424, 255, 179, 90) && matches(1273, 300, 101, 203, 189)));
}

bool renderReport(render::device::GraphicsDevice& graphics, ui::InterfaceRenderBackend& backend,
                  const SectionReport& report, const char* destination, const LayerEvidence* evidence) {
    if (!Rml::LoadFontFace("fonts/Inter.ttf", true) || !Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false)) {
        return false;
    }
    auto* context = Rml::CreateContext("matter-sections", {widthPixels, heightPixels});
    auto* document = context ? context->LoadDocumentFromMemory(sectionLabels(report, evidence)) : nullptr;
    if (!document) {
        return false;
    }
    document->Show();
    if (!context->Update()) {
        return false;
    }
    PresentedFrame frame;
    auto* device = graphics.deviceHandle();
    auto* image = frame.prepare(device, graphics.swapchainFormat(), widthPixels, heightPixels);
    if (!image) {
        return false;
    }
    backend.beginFrameRecording(widthPixels, heightPixels);
    if (!drawSection(backend, report.layers, {104, 254, 392, 392}) ||
        (!evidence && !drawSection(backend, report.band, {580, 254, 784, 392})) || !context->Render()) {
        return false;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return false;
    }
    SDL_GPUColorTargetInfo target{};
    target.texture = image;
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    target.clear_color = {0.047f, 0.063f, 0.082f, 1};
    auto* pass = SDL_BeginGPURenderPass(commands, &target, 1, nullptr);
    if (pass) {
        SDL_EndGPURenderPass(pass);
    }
    if (!pass || !backend.uploadAndDrawFrame(commands, image)) {
        SDL_CancelGPUCommandBuffer(commands);
        backend.finishFrameSubmission(false);
        return false;
    }
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    backend.finishFrameSubmission(submitted);
    if (!submitted) {
        return false;
    }
    frame.publish({});
    const auto pixels = frame.download();
    if (!pixels || !checkWitnessPixels(pixels.get(), !evidence) || !SDL_SavePNG(pixels.get(), destination)) {
        return false;
    }
    std::printf("Rendered %s with %s\n", destination, SDL_GetGPUDeviceDriver(device));
    return true;
}
} // namespace

bool saveSections(const SectionReport& report, const char* destination, const LayerEvidence* evidence) {
    if (evidence && evidence->fields != report.layers.fields) {
        std::fprintf(stderr, "Cannot render a graph and section from different material snapshots.\n");
        return false;
    }
    render::device::GraphicsDevice graphics;
    ui::InterfaceSystemBackend system;
    ui::InterfaceFileBackend files;
    ui::InterfaceRenderBackend backend;
    if (!graphics.initialize(nullptr) || !backend.initialize(graphics)) {
        return false;
    }
    Rml::SetSystemInterface(&system);
    Rml::SetFileInterface(&files);
    Rml::SetRenderInterface(&backend);
    if (!Rml::Initialise()) {
        return false;
    }
    const auto shutdown = [](void*) {
        Rml::Shutdown();
    };
    const std::unique_ptr<void, decltype(shutdown)> interfaceLifetime(&backend, shutdown);
    const bool rendered = renderReport(graphics, backend, report, destination, evidence);
    if (!rendered) {
        std::fprintf(stderr, "Could not render %s: %s\n", destination, SDL_GetError());
    }
    return rendered;
}
} // namespace derivean::application::test
