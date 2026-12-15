// 274 lines keep the physical owner controls, cold reference and device readback in one transfer sequence.
#include "terrain-stream/CheckSurfaceTransfers.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "terrain-stream/SurfaceTransferCoverage.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/fn/PrepareFlightPages.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-render/service/VoxelBuffers.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <numbers>
#include <ranges>
#include <stdexcept>
#include <vector>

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

// A released texture address can be reused. Check the submitted RGBA32F contents
// against the independently rebuilt page, including its trailing owner lists.
void checkResidentAtlas(SDL_GPUDevice* device, SDL_GPUTexture* texture, const render::VoxelTerrain& reference) {
    const auto width = reference.materialTextureWidth;
    const auto height = reference.materialTextureHeight;
    require(texture && (width == 256 || width == 512) && render::completeVoxelStorage(reference),
            "invalid atlas readback dimensions");
    const auto bytes = std::as_bytes(std::span(reference.materialTexels));
    const SDL_GPUTransferBufferCreateInfo allocation{SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
                                                     static_cast<std::uint32_t>(bytes.size()), 0};
    const auto release = [device](SDL_GPUTransferBuffer* buffer) {
        SDL_ReleaseGPUTransferBuffer(device, buffer);
    };
    std::unique_ptr<SDL_GPUTransferBuffer, decltype(release)> download(SDL_CreateGPUTransferBuffer(device, &allocation),
                                                                       release);
    require(download != nullptr, SDL_GetError());
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    require(commands != nullptr, SDL_GetError());
    auto* copy = SDL_BeginGPUCopyPass(commands);
    if (!copy) {
        SDL_CancelGPUCommandBuffer(commands);
        throw std::runtime_error(SDL_GetError());
    }
    const SDL_GPUTextureRegion source{.texture = texture, .w = width, .h = height, .d = 1};
    const SDL_GPUTextureTransferInfo destination{download.get(), 0, width, height};
    SDL_DownloadFromGPUTexture(copy, &source, &destination);
    SDL_EndGPUCopyPass(copy);
    if (!SDL_SubmitGPUCommandBuffer(commands) || !SDL_WaitForGPUIdle(device)) {
        throw std::runtime_error(SDL_GetError());
    }
    const auto* mapped = SDL_MapGPUTransferBuffer(device, download.get(), false);
    require(mapped != nullptr, SDL_GetError());
    const bool matches = std::memcmp(mapped, bytes.data(), bytes.size()) == 0;
    SDL_UnmapGPUTransferBuffer(device, download.get());
    require(matches, "resident atlas differs from the cold page after owner reassignment");
}

// Read the page as submitted. Lists are addressed backwards from the last
// channel, independently of the tile-local exception indices.
std::vector<std::size_t> volumeOrdinals(const render::FlightPage& page, std::size_t slots, std::size_t slot) {
    const auto& channels = page.appearance->materialTexels;
    require(slot < slots && slots * 9 <= channels.size(), "invalid page texture slot");
    const auto available = channels.size() - slots * 8;
    const auto pointCount = page.tiles.front()->source.matter->fields->extents.size();
    const auto word = [&](std::size_t offset) {
        require(offset < available, "owner table overlaps the optical channels");
        const auto value = channels[channels.size() - offset - 1];
        require(std::isfinite(value) && std::trunc(value) == value, "invalid owner channel");
        return value;
    };
    const auto owner = word(slot);
    if (owner == 0) {
        return {};
    }
    if (owner > 0) {
        require(owner <= static_cast<float>(pointCount), "owner outside the source");
        return {static_cast<std::size_t>(owner) - 1};
    }
    require(-owner <= static_cast<float>(available), "invalid connected owner reference");
    const auto start = static_cast<std::size_t>(-owner) - 1;
    require(start >= slots, "connected list overlaps the owner table");
    const auto count = word(start);
    require(count >= 2 && count <= static_cast<float>(pointCount), "invalid connected owner count");
    std::vector<std::size_t> points;
    for (std::size_t index = 0; index < static_cast<std::size_t>(count); ++index) {
        const auto value = word(start + 1 + index);
        require(value >= 0 && value < static_cast<float>(pointCount) &&
                    (points.empty() || points.back() < static_cast<std::size_t>(value)),
                "connected owners are invalid or repeated");
        points.push_back(static_cast<std::size_t>(value));
    }
    return points;
}

// Each isolated native voxel contains the six S01 tetrahedra of a box. Its
// slot takes eight optical channels, one reference, one count and six ordinals.
// The 65th box crosses the exact 1024 channel boundary of a narrow row.
render::FlightPage checkAtlasWidth(std::size_t boxes, std::uint32_t expectedWidth) {
    namespace controls = engine::test::terrainChecks;
    controls::ControlPoints points;
    for (std::size_t index = 0; index < boxes; ++index) {
        const auto column = static_cast<double>(index % 8) * 0.25;
        const auto rowIndex = index / 8;
        const auto row = static_cast<double>(rowIndex) * 0.25;
        controls::addBox(points, {column, row, 0}, {column + 0.125, row + 0.125, 0.125});
    }
    const auto coverage = checked(engine::terrainDetail::buildCoverage(controls::makeSource(points, 1)));
    const std::array tiles{std::make_shared<const engine::terrainDetail::SurfaceTile>(
        checked(engine::terrainDetail::buildSurfaceTile(coverage, {})))};
    render::FlightTerrain terrain;
    const auto prepared = render::prepareFlightPages(terrain, coverage, tiles, nullptr, nullptr);
    require(prepared && terrain.pages.size() == 1, "failed to pack the atlas width control");
    auto& page = terrain.pages.front();
    const auto& atlas = *page.appearance;
    require(page.tiles.front()->source == coverage.source && atlas.materialTextureWidth == expectedWidth &&
                atlas.materialTextureHeight == 1 && atlas.materialTexels.size() == 4 * expectedWidth &&
                atlas.pageFaces.size() == 6 * boxes,
            "connected atlas width or face count mismatch");
    std::vector<unsigned> masks(boxes);
    for (const auto word : atlas.pageFaces) {
        const auto column = word & 63U;
        const auto row = (word >> 6U) & 63U;
        const auto depth = (word >> 12U) & 63U;
        const auto index = column / 2 + 8 * (row / 2);
        require(column < 16 && column % 2 == 0 && row % 2 == 0 && !depth && index < boxes,
                "packed face does not belong to an occupied box");
        masks[index] |= 1U << ((word >> 18U) & 7U);
        const auto owners = volumeOrdinals(page, boxes, word >> 21U);
        const auto start = 6 * index;
        require(std::ranges::equal(owners, std::views::iota(start, start + 6)),
                "packed face lost a physical tetrahedron or borrowed another box");
    }
    require(std::ranges::all_of(masks,
                                [](unsigned mask) {
                                    return mask == 63;
                                }),
            "incomplete box control");
    return std::move(terrain.pages.front());
}

std::size_t checkOwners(const render::FlightPage& previous, const render::FlightPage& current) {
    const auto& before = *previous.appearance;
    const auto& after = *current.appearance;
    require(before.materialTextureWidth == after.materialTextureWidth &&
                before.materialTextureHeight == after.materialTextureHeight && before.faces == after.faces &&
                before.pageFaces == after.pageFaces && before.materialTexels.size() == after.materialTexels.size() &&
                render::faceCount(after) > 0,
            "reordering identical bodies changed the page layout");
    std::size_t slots = 0;
    for (const auto word : after.pageFaces) {
        slots = std::max(slots, std::size_t{word >> 21U} + 1);
    }
    for (const auto& face : after.faces) {
        slots = std::max(slots, std::size_t{face.faceAndMaterial >> 3U} + 1);
    }
    const auto size = after.materialTexels.size();
    require(slots * 9 <= size && std::ranges::equal(std::span(before.materialTexels).first(slots * 8),
                                                    std::span(after.materialTexels).first(slots * 8)),
            "the optical control changed during owner reassignment");
    const auto& original = previous.tiles.front()->source.matter->fields->extents;
    const auto& reordered = current.tiles.front()->source.matter->fields->extents;
    std::size_t changed = 0, connected = 0;
    for (std::size_t slot = 0; slot < slots; ++slot) {
        const auto previousPoints = volumeOrdinals(previous, slots, slot);
        const auto currentPoints = volumeOrdinals(current, slots, slot);
        require(std::ranges::equal(previousPoints, currentPoints,
                                   [&](std::size_t prior, std::size_t updated) {
                                       return prior != updated &&
                                              original.at(prior).cornersMeters == reordered.at(updated).cornersMeters;
                                   }),
                "the page retained an old S01 ordinal under identical optical texels");
        changed += previousPoints.size();
        connected += previousPoints.size() > 1;
    }
    require(changed > 0, "owner reassignment did not exercise the atlas source table");
    return connected;
}
} // namespace

void checkSurfaceTransfers(render::device::GraphicsDevice& graphics) {
    using engine::test::surfaceTransferCoverage;
    constexpr engine::camera::FlightViewport viewport{0, 0, 512, 320};
    render::VoxelBuffers atlasBuffers;
    for (const auto& page : {checkAtlasWidth(64, 256), checkAtlasWidth(65, 512)}) {
        require(atlasBuffers.update(graphics.deviceHandle(), page.appearance), "connected atlas upload failed");
        std::printf("[flight-stream] verified and uploaded %u texels for %zu isolated boxes\n",
                    page.appearance->materialTextureWidth, page.appearance->pageFaces.size() / 6);
    }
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
        std::size_t expectedBytes = 0, connected = 0;
        for (std::size_t index = 0; index < faces.size(); ++index) {
            const auto& page = terrain->pages[index];
            require(page.origin == engine::voxelGrid::VoxelIndex{static_cast<std::int64_t>(index) * 64, 0, 0} &&
                        std::ranges::all_of(page.tiles,
                                            [&](const auto& tile) {
                                                return tile->source == coverage.source;
                                            }) &&
                        *page.appearance == *cold->pages[index].appearance,
                    "cached page differs from a cold build");
            const auto& buffers = resources.voxels(page.appearance);
            require(buffers.faces() && buffers.materials().texture, "missing resident surface allocation");
            if (reassigned) {
                connected += checkOwners(prior->pages[index], page);
                checkResidentAtlas(graphics.deviceHandle(), buffers.materials().texture,
                                   *cold->pages[index].appearance);
            }
            if (index < changedPages) {
                expectedBytes += render::faceStorage(*page.appearance).size() +
                                 page.appearance->materialTexels.size() * sizeof(float);
            } else {
                require(prior && prior->pages[index].appearance == page.appearance && buffers.faces() == faces[index] &&
                            buffers.materials().texture == materials[index],
                        "a stable page lost its device buffer or material texture");
            }
            faces[index] = buffers.faces();
            materials[index] = buffers.materials().texture;
        }
        require(!reassigned || connected > 0, "owner reassignment did not exercise a connected atlas entry");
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
