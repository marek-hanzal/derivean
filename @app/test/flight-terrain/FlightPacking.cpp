#include "flight-terrain/FlightImages.hpp"
#include "terrain-detail/SurfaceOwnerControls.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>
#include <cstdio>
#include <numbers>
#include <set>

namespace derivean::application::test::flightTerrain {
namespace {
void checkPageOwners(GraphicsDevice& graphics) {
    using namespace engine::test::terrainChecks;
    const auto coverage = buildOwnerPage();
    std::vector<render::FlightTile> tiles;
    std::shared_ptr<const render::FlightTerrain> terrain;
    const auto view = side(coverage, {3.5, -8, 2});
    for (const auto lower : ownerTileOrigins) {
        tiles.push_back(surfaceTile(coverage, lower));
        if (tiles.size() < 4) {
            continue;
        }
        const unsigned count = tiles.size() == 4 ? 2048U : 2049U;
        terrain = checked(render::prepareFlightTerrain(coverage, {}, nullptr, terrain.get(), tiles));
        require(terrain->pages.size() == 1, "owner test split a single page");
        const auto& appearance = *terrain->pages.front().appearance;
        const auto& atlas = appearance.materialTexels;
        require(render::faceCount(appearance) == count * 6U &&
                    render::faceStorage(appearance).size() == 6U * count * (count == 2048 ? 4 : 16) &&
                    atlas.size() * sizeof(float) == (count == 2048 ? 9U : 10U) * 8192,
                "incorrect page stride or atlas size");
        std::set<unsigned> owners;
        for (unsigned slot = 0; slot < count; ++slot) {
            const auto owner = atlas.at(atlas.size() - 1 - slot);
            require(owner >= 1 && owner <= count && owners.insert(static_cast<unsigned>(owner)).second,
                    "distinct owners aliased in one material slot");
            require(std::equal(atlas.begin(), atlas.begin() + 8, atlas.begin() + slot * 8),
                    "optical inputs of the owner control differ");
        }
        const auto image = renderImage(graphics, view, *terrain);
        const auto expected = render::faceStorage(appearance).size() + atlas.size() * sizeof(float);
        const auto bytes = graphics.voxelTerrainResources().flight().transfer().uploadedBytes;
        require(bytes == expected, "owner page uploaded a different payload");
        requireSameImage(image, renderImage(graphics, view, *terrain));
        std::printf("[flight-terrain] %u distinct owners with equal optical response | %zu B uploaded\n", count, bytes);
    }
}

void checkSharedPages(GraphicsDevice& graphics) {
    // Each tile has 1024 faces on a horizontal S01 surface. Vary the occupied quadrant by page
    // so an ignored byte offset changes the image. A separate body has matching optics but another owner.
    using engine::test::voxelControl::uniformMatter;
    const auto body = [](double shift) {
        return uniformMatter({{Vector3Double{shift - 64, -64, 2.03125}, Vector3Double{shift + 160, -64, 2.03125},
                               Vector3Double{shift - 64, 160, 2.03125}, Vector3Double{shift + 16, 16, -100}}},
                             0);
    };
    const auto coverage = checked(buildCoverage(makeSource({body(0), body(256)}, 1)));
    const auto view = checked(engine::camera::projectFlight({{16, 16, 34}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                            coverage.source.revision, drawable));
    std::vector<render::FlightTile> tiles;
    for (int row = 0; row < 4; ++row) {
        for (int column = 0; column < 4; ++column) {
            tiles.push_back(surfaceTile(coverage, {64 * column + 32 * (row % 2), 64 * row + 32 * (column % 2), 0}));
        }
    }
    tiles.push_back(surfaceTile(coverage, {2048, 0, 0}));
    auto terrain = *checked(render::prepareFlightTerrain(coverage, {}, nullptr, nullptr, tiles));
    require(terrain.pages.size() == 17, "unexpected shared surface fixture");
    const auto& original = terrain.pages.front().appearance->materialTexels;
    const auto& separate = terrain.pages.back().appearance->materialTexels;
    require(original.size() == separate.size() && original.size() == 1024 && original.back() != separate.back() &&
                std::equal(original.begin(), original.end() - 1, separate.begin()),
            "expected only the owner to differ");
    auto expanded = terrain;
    for (auto& page : expanded.pages) {
        render::FlightTerrain single;
        single.pages.push_back(page);
        page.appearance = unpackPage(single).pages.front().appearance;
    }
    const render::VoxelLighting illumination{200000, {0, 0, 1}};
    const auto reference = renderImage(graphics, view, expanded, illumination);
    requireSameImage(reference, renderImage(graphics, view, terrain, illumination));
    require(nativePixelCount(graphics, view) > 0, "missing shared surface pixels");
    const auto& resources = graphics.voxelTerrainResources().flight();
    constexpr std::size_t faceBytes = 1024 * sizeof(std::uint32_t);
    constexpr std::size_t atlasBytes = 256 * 4 * sizeof(float);
    const auto& first = resources.pageBinding(terrain.pages.front().appearance);
    std::set<std::uint32_t> offsets;
    for (std::size_t index = 0; index < 16; ++index) {
        const auto& binding = resources.pageBinding(terrain.pages[index].appearance);
        require(binding.buffers == first.buffers && binding.sharedAllocationBytes == 16 * faceBytes + atlasBytes &&
                    binding.offsetBytes % faceBytes == 0 && binding.offsetBytes < 16 * faceBytes &&
                    offsets.insert(binding.offsetBytes).second,
                "invalid shared page offset");
    }
    require(resources.pageBinding(terrain.pages.back().appearance).buffers != first.buffers &&
                resources.transfer().uploadedBytes == 17 * faceBytes + 2 * atlasBytes,
            "surface atlas lost the distinct geometric owner");
    // Nine full logical charges cover the original buffer and atlas. Eight no longer do.
    terrain.pages.resize(9);
    const auto retained = renderImage(graphics, view, terrain, illumination);
    require(resources.transfer().reusedPages == 9 && !resources.transfer().uploadedBytes,
            "released a fully accounted flight allocation");
    terrain.pages.resize(8);
    const auto detached = renderImage(graphics, view, terrain, illumination);
    require(resources.transfer().uploadedPages == 8 &&
                resources.transfer().uploadedBytes == 8 * (faceBytes + atlasBytes),
            "kept a shared buffer larger than the surviving reservation");
    expanded.pages.resize(9);
    requireSameImage(retained, renderImage(graphics, view, expanded, illumination));
    expanded.pages.resize(8);
    requireSameImage(detached, renderImage(graphics, view, expanded, illumination));
    std::printf("[flight-terrain] 16 shared offsets | separate owner | 9 retained, 8 repacked | RGB24 matched\n");
}
} // namespace

render::FlightTerrain unpackPage(const render::FlightTerrain& packed) {
    require(packed.pages.size() == 1, "expected one native page");
    const auto& original = *packed.pages.front().appearance;
    require(!original.pageFaces.empty() && original.faces.empty(), "expected compact faces");
    auto full = std::make_shared<render::VoxelTerrain>(original);
    full->pageFaces.clear();
    // Decode the 6-bit coordinates and face metadata independently of voxelFaceAt.
    for (auto word : original.pageFaces) {
        const auto coordinate = [&](unsigned shift) {
            return static_cast<float>((word >> shift) & 63U) * 0.125f;
        };
        const auto index = full->faces.size();
        full->faces.push_back({{coordinate(0), coordinate(6), coordinate(12)}, word >> 18U});
        require(render::voxelFaceAt(original, index) == full->faces.back() &&
                    render::voxelFaceAt(*full, index) == full->faces.back(),
                "display query read a different face than the submitted GPU buffer");
    }
    auto result = packed;
    result.pages.front().appearance = std::move(full);
    return result;
}

void comparePacking(GraphicsDevice& graphics, const Coverage& coverage, const engine::voxelStream::Frame& frame,
                    const render::FlightTile& tile, const FlightView& view, const render::VoxelLighting& lighting) {
    namespace detail = engine::terrainDetail;
    // Both tiles occupy a single page. Only the first tile intersects the native exclusion.
    const auto adjacent = surfaceTile(coverage, {detail::surfaceEdgeVoxels, 0, 0});
    const std::array originals{tile, adjacent};
    const auto pack = [&](bool expand) {
        auto tiles = originals;
        for (auto& source : tiles) {
            require(source->geometry->exposures.size() == 1 && source->geometry->cells.size() > 1,
                    "expected shared surface exposure");
            auto copy = std::make_shared<detail::SurfaceTile>(*source);
            copy->singlePlane = false;
            if (expand) {
                auto geometry = std::make_shared<detail::SurfaceGeometry>(*source->geometry);
                geometry->exposures.assign(geometry->cells.size(), source->geometry->exposures.front());
                std::uint32_t next = 0;
                for (auto& cell : geometry->cells) {
                    cell.firstExposure = next++;
                }
                copy->geometry = std::move(geometry);
            }
            source = std::move(copy);
        }
        return checked(render::prepareFlightTerrain(coverage, {}, &frame, nullptr, tiles));
    };
    const auto shared = pack(false);
    const auto expanded = pack(true);
    const auto extended = unpackPage(*shared);
    require(expanded->pages.size() == 1, "adjacent cells did not share a page");
    const auto& first = *shared->pages.front().appearance;
    const auto& second = *expanded->pages.front().appearance;
    const auto& unpacked = extended.pages.front().appearance->faces;
    const auto bytes = [](const auto& items) {
        return std::as_bytes(std::span(items));
    };
    require(first.origin == second.origin && first.materialTextureWidth == 256 && second.materialTextureWidth == 256 &&
                first.materialTextureHeight == second.materialTextureHeight &&
                (second.pageFaces.empty() ? std::ranges::equal(bytes(unpacked), bytes(second.faces))
                                          : first.pageFaces == second.pageFaces) &&
                std::ranges::equal(bytes(first.materialTexels), bytes(second.materialTexels)) &&
                unpacked.size() + shared->native->faces.size() == tile->faceCount + adjacent->faceCount,
            "shared and per-cell exposure produced different face or texture bytes");
    const auto original = renderImage(graphics, view, *shared, lighting);
    requireSameImage(original, renderImage(graphics, view, *expanded, lighting));
    requireSameImage(original, renderImage(graphics, view, extended, lighting));
    checkPageOwners(graphics);
    checkSharedPages(graphics);
    std::printf("[flight-terrain] adjacent tiles | %zu faces | identical packed faces, atlas and pixels\n",
                unpacked.size());
}
} // namespace derivean::application::test::flightTerrain
