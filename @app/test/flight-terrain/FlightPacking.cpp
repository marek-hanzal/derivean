#include "flight-terrain/FlightControls.hpp"
#include "terrain-detail/SurfaceOwnerControls.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>
#include <cstdio>
#include <set>

namespace derivean::application::test::flightTerrain {
namespace {
void checkPageOwners(GraphicsDevice& graphics) {
    using namespace engine::test::terrainChecks;
    namespace detail = engine::terrainDetail;
    const auto coverage = buildOwnerPage();
    std::vector<render::FlightTile> tiles;
    std::shared_ptr<const render::FlightTerrain> terrain;
    const auto view = side(coverage, {3.5, -8, 2});
    for (const auto lower : ownerTileOrigins) {
        tiles.push_back(
            std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower))));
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
} // namespace

void comparePacking(GraphicsDevice& graphics, const Coverage& coverage, const engine::voxelStream::Frame& frame,
                    const render::FlightTile& tile, const FlightView& view, const render::VoxelLighting& lighting) {
    namespace detail = engine::terrainDetail;
    // Both tiles occupy a single page. Only the first tile intersects the native exclusion.
    const auto adjacent = std::make_shared<const detail::SurfaceTile>(
        checked(detail::buildSurfaceTile(coverage, {detail::surfaceEdgeVoxels, 0, 0})));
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
    require(shared->pages.size() == 1 && expanded->pages.size() == 1, "adjacent cells did not share a page");
    const auto& first = *shared->pages.front().appearance;
    const auto& second = *expanded->pages.front().appearance;
    // Independently decode the compact representation to compare a full face set,
    // including the native exclusion and the zero and high coordinate bits.
    std::vector<render::VoxelFaceInstance> unpacked;
    for (auto word : first.pageFaces) {
        const auto coordinate = [&](unsigned shift) {
            return static_cast<float>((word >> shift) & 63U) * 0.125f;
        };
        unpacked.push_back({{coordinate(0), coordinate(6), coordinate(12)}, word >> 18U});
    }
    const auto bytes = [](const auto& items) {
        return std::as_bytes(std::span(items));
    };
    require(first.origin == second.origin && first.materialTextureWidth == 256 && second.materialTextureWidth == 256 &&
                first.materialTextureHeight == second.materialTextureHeight && !first.pageFaces.empty() &&
                (second.pageFaces.empty() ? std::ranges::equal(bytes(unpacked), bytes(second.faces))
                                          : first.pageFaces == second.pageFaces) &&
                std::ranges::equal(bytes(first.materialTexels), bytes(second.materialTexels)) &&
                unpacked.size() + shared->native->faces.size() == tile->faceCount + adjacent->faceCount,
            "shared and per-cell exposure produced different face or texture bytes");
    auto full = std::make_shared<render::VoxelTerrain>(first);
    full->faces = unpacked;
    full->pageFaces.clear();
    for (std::size_t index = 0; index < unpacked.size(); ++index) {
        require(render::voxelFaceAt(first, index) == unpacked[index] &&
                    render::voxelFaceAt(*full, index) == unpacked[index],
                "display query read a different face than the submitted GPU buffer");
    }
    auto extended = *shared;
    extended.pages.front().appearance = std::move(full);
    const auto original = renderImage(graphics, view, *shared, lighting);
    requireSameImage(original, renderImage(graphics, view, *expanded, lighting));
    requireSameImage(original, renderImage(graphics, view, extended, lighting));
    checkPageOwners(graphics);
    std::printf("[flight-terrain] adjacent tiles | %zu faces | identical packed faces, atlas and pixels\n",
                unpacked.size());
}
} // namespace derivean::application::test::flightTerrain
