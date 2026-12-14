#include "terrain-stream/CheckSurfaceTransfers.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "terrain-stream/SurfaceTransferCoverage.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"
#include <algorithm>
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

void checkOwners(const render::FlightPage& previous, const render::FlightPage& current) {
    const auto& before = *previous.appearance;
    const auto& after = *current.appearance;
    require(before.faces == after.faces && before.pageFaces == after.pageFaces &&
                before.materialTexels.size() == after.materialTexels.size() && render::faceCount(after) > 0,
            "reordering identical bodies changed the page layout");
    std::size_t slots = 0;
    for (const auto word : after.pageFaces) {
        slots = std::max(slots, std::size_t{word >> 21} + 1);
    }
    for (const auto& face : after.faces) {
        slots = std::max(slots, std::size_t{face.faceAndMaterial >> 3} + 1);
    }
    const auto size = after.materialTexels.size();
    require(slots * 9 <= size && std::ranges::equal(std::span(before.materialTexels).first(slots * 8),
                                                    std::span(after.materialTexels).first(slots * 8)),
            "the optical control changed during owner reassignment");
    std::size_t changed = 0;
    for (std::size_t slot = 0; slot < slots; ++slot) {
        const auto oldOwner = static_cast<std::size_t>(before.materialTexels[size - slot - 1]);
        const auto newOwner = static_cast<std::size_t>(after.materialTexels[size - slot - 1]);
        if (!oldOwner) {
            require(!newOwner, "an ambiguous owner acquired an unrelated source");
            continue;
        }
        const auto& original = previous.tiles.front()->source.matter->fields->extents;
        const auto& reordered = current.tiles.front()->source.matter->fields->extents;
        require(newOwner && oldOwner != newOwner &&
                    original.at(oldOwner - 1).cornersMeters == reordered.at(newOwner - 1).cornersMeters,
                "the page retained an old S01 ordinal under identical optical texels");
        ++changed;
    }
    require(changed > 0, "owner reassignment did not exercise the atlas source table");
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
                            std::size_t changedPages, bool reassigned = false) {
        const auto view = checked(engine::camera::projectFlight(
            {{16, 2, 24}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2}, coverage.source.revision, viewport));
        const auto prior = terrain;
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
            if (reassigned) {
                checkOwners(prior->pages[index], page);
                require(materials[index] != buffers.materials().texture, "the previous atlas survived an owner change");
            }
            if (index < changedPages) {
                expectedBytes += render::faceStorage(*page.appearance).size() +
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
    submit("owner reassignment", surfaceTransferCoverage(101, 8, 1, 2700, true), 4, true);
    require(SDL_WaitForGPUIdle(graphics.deviceHandle()), "surface transfers did not complete");
}
} // namespace derivean::application::test
