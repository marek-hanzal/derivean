#include "terrain-stream/CheckSurfaceTransfers.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "terrain-stream/SurfaceTransferCoverage.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::application::test {
namespace {
using engine::terrainStream::SurfaceSet;
using engine::test::require;
using engine::test::planetChecks::checked;

SurfaceSet prepareTiles(const engine::terrainDetail::Coverage& coverage, const SurfaceSet& previous) {
    SurfaceSet next;
    for (std::int64_t column = 0; column < 8; ++column) {
        const engine::voxelGrid::VoxelIndex lower{column * 32, 0, 0};
        auto tile = engine::terrainStream::reuseSurface(previous, lower, coverage.source);
        if (!tile) {
            tile = std::make_shared<const engine::terrainDetail::SurfaceTile>(
                checked(engine::terrainDetail::buildSurfaceTile(coverage, lower)));
        }
        require(engine::terrainStream::addSurface(next, std::move(tile)), "surface transfer control was truncated");
    }
    return next;
}
} // namespace

void checkSurfaceTransfers(render::device::GraphicsDevice& graphics) {
    using engine::test::surfaceTransferCoverage;
    constexpr engine::camera::FlightViewport viewport{0, 0, 512, 320};
    render::FlightResources resources;
    SurfaceSet previous;
    std::shared_ptr<const render::FlightTerrain> terrain;
    std::array<SDL_GPUBuffer*, 4> faces{};
    std::array<SDL_GPUTexture*, 4> materials{};
    const auto submit = [&](const char* label, const engine::terrainDetail::Coverage& coverage,
                            std::size_t changedPages) {
        const auto view = checked(engine::camera::projectFlight(
            {{16, 2, 24}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2}, coverage.source.revision, viewport));
        previous = prepareTiles(coverage, previous);
        // Keep only surface pages in the upload so coarse triangles cannot hide extra page transfers.
        terrain = checked(render::prepareFlightTerrain(coverage, {}, nullptr, terrain.get(), previous.tiles));
        const auto rebuilt = prepareTiles(coverage, {});
        const auto cold = checked(render::prepareFlightTerrain(coverage, {}, nullptr, nullptr, rebuilt.tiles));
        require(terrain->pages.size() == faces.size() && cold->pages.size() == faces.size(),
                "expected four surface pages");
        require(resources.update(graphics.deviceHandle(), *terrain, view, viewport.widthPixels, viewport.heightPixels),
                "surface upload failed");
        std::size_t expectedBytes = 0;
        for (std::size_t index = 0; index < faces.size(); ++index) {
            const auto& page = terrain->pages[index];
            require(page.origin == engine::voxelGrid::VoxelIndex{static_cast<std::int64_t>(index) * 64, 0, 0} &&
                        *page.appearance == *cold->pages[index].appearance,
                    "cached page differs from a cold build");
            const auto& buffers = resources.voxels(page.appearance);
            require(buffers.faces() && buffers.materials().texture, "missing resident surface allocation");
            if (index < changedPages) {
                expectedBytes += page.appearance->faces.size() * sizeof(render::VoxelFaceInstance) +
                                 page.appearance->materialTexels.size() * sizeof(float);
            } else {
                require(buffers.faces() == faces[index] && buffers.materials().texture == materials[index],
                        "a stable page lost its device buffer or material texture");
            }
            faces[index] = buffers.faces();
            materials[index] = buffers.materials().texture;
        }
        const auto& transfer = resources.transfer();
        std::printf("[flight-stream] %s | uploaded %zu pages %zu B | reused %zu pages\n", label, transfer.uploadedPages,
                    transfer.uploadedBytes, transfer.reusedPages);
        require(transfer.uploadedPages == changedPages && transfer.reusedPages == faces.size() - changedPages &&
                    transfer.uploadedBytes == expectedBytes,
                "unexpected surface page traffic");
    };
    submit("initial", surfaceTransferCoverage(100, 1), 4);
    submit("unchanged", surfaceTransferCoverage(100, 2), 0);
    submit("remote motion", surfaceTransferCoverage(101, 3), 0);
    submit("arrival", surfaceTransferCoverage(1, 4), 1);
    submit("departure", surfaceTransferCoverage(101, 5), 1);
    submit("plane displacement", surfaceTransferCoverage(101, 6, 1), 4);
    submit("heating", surfaceTransferCoverage(101, 7, 1, 2700), 4);
    require(SDL_WaitForGPUIdle(graphics.deviceHandle()), "surface transfers did not complete");
}
} // namespace derivean::application::test
