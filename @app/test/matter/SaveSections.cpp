#include "SectionImage.hpp"
#include "SectionReport.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "opaque/fn/DrawOpaqueSurfaces.hpp"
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
#include <stdexcept>

namespace derivean::application::test {
namespace {

constexpr int widthPixels = 1440;
constexpr int heightPixels = 900;
constexpr std::array colors{SDL_FColor{101.0f / 255, 203.0f / 255, 189.0f / 255, 1},
                            SDL_FColor{1, 179.0f / 255, 90.0f / 255, 1}};

bool drawSections(ui::InterfaceRenderBackend& backend, std::span<const SDL_Vertex> triangles) {
    if (triangles.empty()) {
        return false;
    }
    std::vector<Rml::Vertex> vertices;
    std::vector<int> indices;
    const auto channel = [](float value) {
        return static_cast<Rml::byte>(std::lround(255 * value));
    };
    for (const auto& vertex : triangles) {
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

bool checkWitnessPixels(SDL_Surface* pixels, std::span<const SectionImage::Witness> witnesses) {
    for (const auto& [column, row, red, green, blue] : witnesses) {
        Uint8 actualRed = 0, actualGreen = 0, actualBlue = 0, alpha = 0;
        if (!SDL_ReadSurfacePixel(pixels, column, row, &actualRed, &actualGreen, &actualBlue, &alpha) ||
            std::abs(int(actualRed) - red) > 1 || std::abs(int(actualGreen) - green) > 1 ||
            std::abs(int(actualBlue) - blue) > 1) {
            std::fprintf(stderr, "Section pixel (%d,%d) was (%u,%u,%u), expected (%d,%d,%d) within one channel unit.\n",
                         column, row, actualRed, actualGreen, actualBlue, red, green, blue);
            return false;
        }
    }
    return true;
}

bool renderReport(render::device::GraphicsDevice& graphics, ui::InterfaceRenderBackend& backend,
                  const SectionImage& report, const char* destination) {
    if (!Rml::LoadFontFace("fonts/Inter.ttf", true) || !Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false)) {
        return false;
    }
    auto* context = Rml::CreateContext("matter-sections", {widthPixels, heightPixels});
    auto* document = context ? context->LoadDocumentFromMemory(report.labels) : nullptr;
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
    if (!drawSections(backend, report.triangles) || !context->Render()) {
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
    if (!pass || !render::drawOpaqueSurfaces(graphics, commands, image, widthPixels, heightPixels, report.surfaces) ||
        !backend.uploadAndDrawFrame(commands, image)) {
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
    if (!pixels || !checkWitnessPixels(pixels.get(), report.witnesses)) {
        return false;
    }
    if (report.verifyPixels) {
        report.verifyPixels(pixels.get());
    }
    if (destination && !SDL_SavePNG(pixels.get(), destination)) {
        return false;
    }
    std::printf("Rendered %s with %s\n", destination ? destination : "calibration", SDL_GetGPUDeviceDriver(device));
    return true;
}
} // namespace

void appendSection(SectionImage& image, const world::SectionReading& reading, SDL_FRect viewport,
                   std::span<const SDL_FColor> palette) {
    const auto triangles = render::projectSection(reading, viewport, palette);
    if (!triangles) {
        throw std::runtime_error(triangles.error());
    }
    image.triangles.append_range(*triangles);
}

bool saveSections(const SectionReport& report, const char* destination, const LayerEvidence* evidence) {
    if (evidence && evidence->fields != report.layers.fields) {
        std::fprintf(stderr, "Cannot render a graph and section from different material snapshots.\n");
        return false;
    }
    SectionImage image;
    image.labels = sectionLabels(report, evidence);
    appendSection(image, report.layers, {104, 254, 392, 392}, colors);
    image.witnesses = {{189, 274, 132, 198, 169}, {189, 436, 12, 16, 21}, {189, 625, 132, 198, 169}};
    if (!evidence) {
        appendSection(image, report.band, {580, 254, 784, 392}, colors);
        image.witnesses.insert(image.witnesses.end(),
                               {{654, 577, 255, 179, 90}, {1273, 424, 255, 179, 90}, {1273, 300, 101, 203, 189}});
    }
    return saveSectionImage(image, destination);
}

bool saveSectionImage(const SectionImage& report, const char* destination) {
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
    const bool rendered = renderReport(graphics, backend, report, destination);
    if (!rendered) {
        std::fprintf(stderr, "Could not render %s: %s\n", destination ? destination : "calibration", SDL_GetError());
    }
    return rendered;
}
} // namespace derivean::application::test
