#include "flight-terrain/FlightControls.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-render/fn/DrawFlightVoxels.hpp"
#include "voxel-render/fn/FitFlightTerrain.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
SDL_GPUTexture* SDLCALL denyProvenance(SDL_GPUDevice* device, const SDL_GPUTextureCreateInfo* information) {
    if (information->format == SDL_GPU_TEXTUREFORMAT_R32_FLOAT) {
        SDL_SetError("controlled R32 allocation failure");
        return nullptr;
    }
    return SDL_CreateGPUTexture(device, information);
}
} // namespace

void checkFlightResize(GraphicsDevice& graphics) {
    ControlPoints points;
    addBox(points, {-1, 1.953125, 6370999}, {1, 3, 6371002});
    const auto source = makeSource(points, 1, 1800);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-2, 6, 50968006}, {3, 18, 50968011}});
    const auto terrain = prepare(coverage, &frame);
    const auto view = checked(engine::camera::projectFlight({{0.0625, 1, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024},
                                                            source.revision, {0, 0, 1440, 900}));
    auto& resources = graphics.voxelTerrainResources().flight();
    const auto original = renderImage(graphics, view, *terrain);
    auto panel = view;
    panel.viewport = {0, 0, 3456, 2234};
    auto full = panel;
    full.viewport.heightPixels = 2168;
    require(render::fitFlightTerrain(terrain, panel, 3456, 2234) == terrain &&
                render::fitFlightTerrain(terrain, full, 3456, 2168) == terrain,
            "a supported drawable lost its native representation");
    const auto exterior = renderImage(graphics, view, *prepare(coverage));
    const auto checkExterior = [&](unsigned width, unsigned height) {
        auto oversized = view;
        oversized.viewport = {0, 0, width, height};
        require(!resources.update(graphics.deviceHandle(), *terrain, oversized, width, height) &&
                    std::string_view(SDL_GetError()) == "Native flight depth exceeds the terrain budget",
                "over-budget control did not fail before allocation");
        SDL_ClearError();
        const auto fitted = render::fitFlightTerrain(terrain, oversized, width, height);
        require(fitted && !fitted->native && fitted->pages.empty() && fitted->revision == terrain->revision &&
                    fitted->regions == terrain->regions && fitted->interfaces == terrain->interfaces &&
                    render::fitFlightTerrain(fitted, oversized, width, height) == fitted,
                "fallback changed the exterior or retained a native pick");
        require(resources.update(graphics.deviceHandle(), *fitted, oversized, width, height) &&
                    !resources.nativeDepth() && !resources.firstInterface().texture && !resources.nextBoundary(),
                "oversized exterior could not be uploaded");
        std::printf("[flight-terrain] drawable %ux%u | native attachments %zu exceed %zu, exterior %zu bytes\n", width,
                    height, width * height * render::flightAttachmentBytesPerPixel, render::flightBudgetBytes,
                    resources.transfer().residentBytes);
        requireSameImage(exterior, renderImage(graphics, view, *fitted));
    };
    checkExterior(6144, 3840);
    checkExterior(7680, 4320);
    requireSameImage(original, renderImage(graphics, view, *terrain));
    const auto resize = [&](const FlightView& target) {
        const auto image = renderImage(graphics, target, *terrain);
        const auto& transfer = resources.transfer();
        std::printf("[flight-terrain] resize %ux%u | retained %zu resident %zu charged %zu wait %d reused %zu pages\n",
                    target.viewport.widthPixels, target.viewport.heightPixels, transfer.retainedBytes,
                    transfer.residentBytes, transfer.chargedBytes, transfer.waitedForRetirement, transfer.reusedPages);
        require(transfer.reusedPages && transfer.waitedForRetirement &&
                    transfer.chargedBytes == transfer.residentBytes &&
                    transfer.chargedBytes <= render::flightBudgetBytes,
                "resize retained stale attachments or discarded shared pages");
        requireSameImage(image, renderImage(graphics, target, *terrain));
        require(!resources.transfer().waitedForRetirement && !resources.transfer().uploadedBytes,
                "stationary frame drained the queue");
    };
    resize(panel);
    resize(full);
    auto rotated = full;
    rotated.right = {-1, 0, 0};
    rotated.forward = {0, -1, 0};
    static_cast<void>(renderImage(graphics, rotated, *terrain));
    require(!resources.transfer().waitedForRetirement, "turn at constant size drained the queue");
    require(!render::prepareFlightDraw(graphics, 1440, 900, view, *terrain, denyProvenance) &&
                std::string_view(SDL_GetError()) == "controlled R32 allocation failure" && !graphics.depthTexture() &&
                !resources.nativeDepth() && !resources.firstInterface().texture && !resources.nextBoundary(),
            "a failed replacement kept a partial depth set");
    SDL_ClearError();
    requireSameImage(original, renderImage(graphics, view, *terrain));
    require(resources.transfer().waitedForRetirement &&
                resources.transfer().chargedBytes == resources.transfer().residentBytes,
            "recovery omitted the failed allocation from pending work");
    const auto prior = resources.transfer().chargedBytes;
    const auto localBytes =
        render::faceStorage(*terrain->native).size() + terrain->native->materialTexels.size() * sizeof(float);
    const auto standalone = [&] {
        return readGpuImage(graphics, 1440, 900, {0, 0, 0, 1}, [&](auto* commands, auto* image) {
            return render::drawFlightVoxels(graphics, commands, image, 1440, 900, view, terrain->native, light);
        });
    };
    const auto local = standalone();
    requireSameImage(local, standalone());
    requireSameImage(original, renderImage(graphics, view, *terrain));
    const auto& transfer = resources.transfer();
    const auto expected = prior + localBytes + transfer.residentBytes;
    std::printf("[flight-terrain] same-size local to flight | local %zu, charged %zu expected %zu wait %d\n",
                localBytes, transfer.chargedBytes, expected, transfer.waitedForRetirement);
    require(!transfer.waitedForRetirement && transfer.chargedBytes == expected && expected <= render::flightBudgetBytes,
            "an unchanged local payload was omitted or double charged on entering flight");
    std::printf(
        "[flight-terrain] resize | same-size turn no wait, rejected third attachment, 1440x900 recovery identical\n");
}
} // namespace derivean::application::test::flightTerrain
