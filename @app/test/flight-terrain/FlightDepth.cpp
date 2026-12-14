#include "flight-terrain/FlightControls.hpp"
#include "voxel-render/fn/FlightInterfaces.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <bit>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
unsigned readDepth(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row) {
    // Copy complete D32 subresources with the same aligned pitch as the desktop readback.
    const auto& flight = graphics.voxelTerrainResources().flight();
    const std::array targets{graphics.depthTexture(), flight.nextBoundary(), flight.nativeDepth(),
                             flight.firstInterface().texture};
    auto* device = graphics.deviceHandle();
    const auto width = view.viewport.widthPixels;
    const auto height = view.viewport.heightPixels;
    const unsigned stride = ((width + 63) / 64) * 64;
    const unsigned plane = stride * ((height + 1) / 2 * 2);
    const SDL_GPUTransferBufferCreateInfo info{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                               static_cast<unsigned>(targets.size() * plane * sizeof(float)), 0};
    const auto release = [device](SDL_GPUTransferBuffer* transfer) {
        SDL_ReleaseGPUTransferBuffer(device, transfer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(release)> transfer(SDL_CreateGPUTransferBuffer(device, &info),
                                                                       release);
    require(transfer != nullptr, SDL_GetError());
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    require(commands != nullptr, SDL_GetError());
    auto* pass = SDL_BeginGPUCopyPass(commands);
    if (!pass) {
        SDL_CancelGPUCommandBuffer(commands);
        throw std::runtime_error(SDL_GetError());
    }
    for (unsigned index = 0; index < targets.size(); ++index) {
        SDL_GPUTextureRegion source{};
        source.texture = targets[index];
        source.w = width;
        source.h = height;
        source.d = 1;
        const SDL_GPUTextureTransferInfo destination{
            transfer.get(), static_cast<unsigned>(plane * index * sizeof(float)), stride, height};
        SDL_DownloadFromGPUTexture(pass, &source, &destination);
    }
    SDL_EndGPUCopyPass(pass);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    require(fence != nullptr, SDL_GetError());
    const bool ready = SDL_WaitForGPUFences(device, true, &fence, 1);
    SDL_ReleaseGPUFence(device, fence);
    require(ready, SDL_GetError());
    const auto* values = static_cast<const float*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
    require(values != nullptr, SDL_GetError());
    const auto offset = row * stride + column;
    const auto first = values[offset];
    const auto second = values[plane + offset];
    const auto native = values[2 * plane + offset];
    const auto sources = std::bit_cast<unsigned>(values[3 * plane + offset]);
    SDL_UnmapGPUTransferBuffer(device, transfer.get());
    std::printf("[flight-terrain] D32 %u,%u | first %.10g %08x second %.10g %08x native %.10g %08x R32 %08x\n", column,
                row, first, std::bit_cast<unsigned>(first), second, std::bit_cast<unsigned>(second), native,
                std::bit_cast<unsigned>(native), sources);
    return sources;
}

void adjoiningTriangles() {
    namespace detail = engine::terrainDetail;
    const Vector3Double lower{}, right{1, 0, 0}, upper{0, 1, 0}, normal{0, 0, 1};
    auto region = std::make_shared<detail::Region>();
    region->triangles.push_back({{lower, right, upper}, normal, 16383});
    region->triangles.push_back({{right, lower, Vector3Double{0, -1, 0}}, normal, 0});
    Coverage coverage{};
    coverage.regions.push_back(region);
    const auto pair = checked(render::prepareFlightInterfaces(coverage, {}));
    require(pair->sources.front() == std::vector<std::uint32_t>{16383, 16383U << 14}, "first or last source was lost");
    // Add a second admissible source. Preserve the actual point on the
    // middle face, while each outer triangle still has one proven neighbour.
    auto next = std::make_shared<detail::Region>();
    next->triangles.push_back({{upper, right, Vector3Double{1, 1, 0}}, normal, 7});
    coverage.regions.push_back(next);
    const auto connected = checked(render::prepareFlightInterfaces(coverage, pair));
    require(connected->sources.front().front() == 0x0fffffffu && connected->sources[0][1] == (16383U << 14) &&
                connected->sources[1][0] == ((16383U << 14) | 7),
            "an ambiguous neighbour changed the occupied point or rejected both exterior neighbours");
    auto tilted = std::make_shared<detail::Region>(*region);
    tilted->triangles[1].cornersMeters[2].coordinateZ = std::ldexp(1., -40);
    coverage.regions = {tilted};
    const auto split = checked(render::prepareFlightInterfaces(coverage, connected));
    require(split->sources.front() == std::vector<std::uint32_t>{0x0fffffffu, 0},
            "an almost parallel triangle supplied the source of a displaced grazing surface");
}
} // namespace

void measureDepth(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row) {
    readDepth(graphics, view, column, row);
}

void checkFlightSources(GraphicsDevice& graphics) {
    adjoiningTriangles();
    ControlPoints points;
    addBox(points, {-1, 1, -1}, {1, 2, 1});
    const auto coverage = checked(buildCoverage(makeSource(points, 1)));
    const auto frame = nativeFrame(coverage.source, {{-2, 7, -2}, {2, 17, 2}});
    const auto base = prepare(coverage, &frame);
    // Exercise the packed vertex attribute and both R32 signs on a real
    // opaque draw. Vary only the metadata being transported by the GPU.
    for (bool inside : {false, true}) {
        const auto view =
            checked(engine::camera::projectFlight({{0.0625, inside ? 1.5 : 0, 0.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024},
                                                  coverage.source.revision, {0, 0, 65, 65}));
        for (auto pair : {0U, 0x3fffU, 0x0fffc000U, 0x0fffffffU}) {
            auto terrain = *base;
            for (auto& region : terrain.regions) {
                auto copy = std::make_shared<render::FlightRegion>(*region);
                for (auto& triangle : copy->triangles) {
                    triangle.sourcePair = pair;
                }
                region = std::move(copy);
            }
            renderImage(graphics, view, terrain);
            require(readDepth(graphics, view, 32, 32) == ((inside ? 0xb8000000U : 0x38000000U) + pair),
                    "signed interface bits changed in the GPU attachment");
        }
        auto absent = *base;
        absent.regions.clear();
        renderImage(graphics, view, absent);
        require(readDepth(graphics, view, 32, 32) == 0, "missing interface did not clear to zero");
    }
}
} // namespace derivean::application::test::flightTerrain
