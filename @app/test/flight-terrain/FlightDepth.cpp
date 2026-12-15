#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "voxel-render/fn/FlightInterfaces.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <bit>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
std::vector<std::uint32_t> downloadTargets(GraphicsDevice& graphics, std::span<SDL_GPUTexture* const> targets,
                                           unsigned width, unsigned height, unsigned wordsPerPixel) {
    auto* device = graphics.deviceHandle();
    const unsigned stride = ((width + 63) / 64) * 64;
    const unsigned plane = wordsPerPixel * stride * ((height + 1) / 2 * 2);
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
    const auto* values = static_cast<const std::uint32_t*>(SDL_MapGPUTransferBuffer(device, transfer.get(), false));
    require(values != nullptr, SDL_GetError());
    std::vector<std::uint32_t> words(values, values + targets.size() * plane);
    SDL_UnmapGPUTransferBuffer(device, transfer.get());
    return words;
}

unsigned readDepth(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row) {
    // Copy complete 32-bit subresources with the same aligned pitch as the desktop readback.
    const auto& flight = graphics.voxelTerrainResources().flight();
    const std::array targets{graphics.depthTexture(), flight.nativeDepth(), flight.nativeColor(),
                             flight.firstInterface().texture};
    const auto width = graphics.depthWidthPixels();
    const auto height = graphics.depthHeightPixels();
    const unsigned stride = ((width + 63) / 64) * 64;
    const unsigned plane = stride * ((height + 1) / 2 * 2);
    const auto values = downloadTargets(graphics, targets, width, height, 1);
    require(column < view.viewport.widthPixels && row < view.viewport.heightPixels, "depth sample outside viewport");
    const auto offset = (row + view.viewport.topPixels) * stride + column + view.viewport.leftPixels;
    const auto first = std::bit_cast<float>(values[offset]);
    const auto nearest = std::bit_cast<float>(values[plane + offset]);
    const unsigned alpha = values[2 * plane + offset] >> 24U;
    const auto sources = values[3 * plane + offset];
    std::printf("[flight-terrain] D32 %u,%u | first %.10g %08x nearest %.10g %08x native alpha %u R32 %08x\n", column,
                row, first, std::bit_cast<unsigned>(first), nearest, std::bit_cast<unsigned>(nearest), alpha, sources);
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
    require(pair->sources.front() == std::vector<std::uint32_t>{16383, 16383U << 14U}, "first or last source was lost");
    // Add a second admissible source. Preserve the actual point on the
    // middle face, while each outer triangle still has one proven neighbour.
    auto next = std::make_shared<detail::Region>();
    next->triangles.push_back({{upper, right, Vector3Double{1, 1, 0}}, normal, 7});
    coverage.regions.push_back(next);
    const auto connected = checked(render::prepareFlightInterfaces(coverage, pair));
    require(connected->sources.front().front() == 0x0fffffffu && connected->sources[0][1] == (16383U << 14U) &&
                connected->sources[1][0] == ((16383U << 14U) | 7U),
            "an ambiguous neighbour changed the occupied point or rejected both exterior neighbours");
    auto tilted = std::make_shared<detail::Region>(*region);
    tilted->triangles[1].cornersMeters[2].coordinateZ = std::ldexp(1., -40);
    coverage.regions = {tilted};
    const auto split = checked(render::prepareFlightInterfaces(coverage, connected));
    require(split->sources.front() == std::vector<std::uint32_t>{0x0fffffffu, 0},
            "an almost parallel triangle supplied the source of a displaced grazing surface");
}
} // namespace

std::vector<std::uint8_t> readCoverage(GraphicsDevice& graphics, const FlightView& view) {
    constexpr render::FlightCoverageBudget budget{};
    constexpr auto scale = render::FlightCoverageBudget::samplesPerAxis;
    static_assert(scale == 4 && std::endian::native == std::endian::little);
    const auto& atlas = graphics.voxelTerrainResources().flight().coverage();
    const auto [left, top, width, height] = view.viewport;
    // Outside the atlas the centre sample is still binary. The caller tests
    // the final RGB image for a hit before applying this area fraction.
    std::vector<std::uint8_t> result(width * height, 16);
    if (!atlas.samples) {
        return result;
    }
    require(atlas.plan.view == view, "coverage readback belongs to another view");
    const auto words = downloadTargets(graphics, std::array{atlas.samples.get()}, budget.atlasWidthPixels,
                                       budget.atlasHeightPixels, 2);
    for (const auto& rectangle : atlas.plan.rectangles) {
        const auto& area = rectangle.drawable;
        for (unsigned row = 0; row < area.heightPixels; ++row) {
            for (unsigned column = 0; column < area.widthPixels; ++column) {
                unsigned count = 0;
                for (unsigned vertical = 0; vertical < scale; ++vertical) {
                    const auto y = rectangle.atlas.topPixels + row * scale + vertical;
                    for (unsigned horizontal = 0; horizontal < scale; ++horizontal) {
                        const auto x = rectangle.atlas.leftPixels + column * scale + horizontal;
                        // Magnitude measures S01 coverage. The sign only controls composition with a native winner.
                        const auto alpha = (words.at(2 * (y * budget.atlasWidthPixels + x) + 1) >> 16U) & 0x7fffU;
                        require(alpha == 0 || alpha == 0x3c00, "non-binary RGBA16F coverage sample");
                        count += alpha != 0;
                    }
                }
                result.at((area.topPixels - top + row) * width + area.leftPixels - left + column) =
                    static_cast<std::uint8_t>(count);
            }
        }
    }
    return result;
}

std::vector<float> nativeDepths(GraphicsDevice& graphics, const FlightView& view) {
    const auto [left, top, width, height] = view.viewport;
    const auto targetWidth = graphics.depthWidthPixels();
    const auto targetHeight = graphics.depthHeightPixels();
    require(left + width <= targetWidth && top + height <= targetHeight, "depth viewport outside target");
    const unsigned stride = ((targetWidth + 63) / 64) * 64;
    const auto& flight = graphics.voxelTerrainResources().flight();
    const auto values =
        downloadTargets(graphics, std::array{flight.nativeDepth(), flight.nativeColor()}, targetWidth, targetHeight, 1);
    // D32 can also contain the second physical crossing or a blocking voxel exit.
    const auto plane = values.size() / 2;
    std::vector<float> depths(width * height);
    for (unsigned row = 0; row < height; ++row) {
        for (unsigned column = 0; column < width; ++column) {
            const auto offset = (row + top) * stride + left + column;
            if (values[plane + offset] >> 24U) {
                depths[row * width + column] = std::bit_cast<float>(values[offset]);
            }
        }
    }
    return depths;
}

std::size_t nativePixelCount(GraphicsDevice& graphics, const FlightView& view) {
    const auto values = nativeDepths(graphics, view);
    return values.size() - std::ranges::count(values, 0.f);
}

double readNativeDistance(GraphicsDevice& graphics, const FlightView& view, unsigned column, unsigned row) {
    const auto ray = checked(engine::camera::pixelRay(view, column, row));
    const auto values = nativeDepths(graphics, view);
    const auto depth = values.at(row * view.viewport.widthPixels + column);
    const double forward = world::computeDotProduct(ray.direction, view.forward);
    return depth > 0
               ? (view.nearMeters * view.farMeters / (depth * (view.farMeters - view.nearMeters) + view.nearMeters) -
                  view.nearMeters) /
                     forward
               : 0;
}

double wallErrorPixels(const FlightView& view, const engine::voxelView::Ray& ray, double distanceMeters,
                       double Vector3Double::* axis, double planeMeters) {
    // At grazing incidence a small normal error is amplified along the ray.
    // Project the D32 hit back onto the exact voxel plane before comparing with the sample centre.
    const auto hit = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, distanceMeters));
    auto plane = hit;
    plane.*axis = planeMeters;
    const auto sample = engine::camera::clipPosition(view, hit).value();
    const auto projected = engine::camera::clipPosition(view, plane).value();
    return 0.5 * std::hypot((sample.coordinateX - projected.coordinateX) * view.viewport.widthPixels,
                            (sample.coordinateY - projected.coordinateY) * view.viewport.heightPixels);
}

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
                                                  coverage.source.revision, {43, 37, 65, 65}));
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
