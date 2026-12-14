#include "voxel-render/fn/PrepareFlightPages.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-render/fn/VoxelAtlas.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>
#include <map>
#include <vector>

namespace derivean::render {
namespace {
using namespace engine::voxelGrid;
using engine::terrainDetail::surfaceEdgeVoxels;

// A page groups at most eight adjacent tiles. Even one distinct material per cell fits the atlas.
VoxelIndex pageOrigin(VoxelIndex lower) {
    constexpr auto side = surfaceEdgeVoxels * 2;
    const auto anchor = [](std::int64_t index) {
        return index - (index % side + side) % side;
    };
    return {anchor(lower.coordinateX), anchor(lower.coordinateY), anchor(lower.coordinateZ)};
}

bool validBox(VoxelBox box) {
    const auto aligned = [](std::int64_t lower, std::int64_t upper) {
        return lower % surfaceEdgeVoxels == 0 && upper - lower == surfaceEdgeVoxels;
    };
    return validGeometryBox(box) && aligned(box.lower.coordinateX, box.upper.coordinateX) &&
           aligned(box.lower.coordinateY, box.upper.coordinateY) &&
           aligned(box.lower.coordinateZ, box.upper.coordinateZ);
}

std::expected<std::shared_ptr<const VoxelTerrain>, std::string> pack(const FlightPage& page) {
    auto output = std::make_shared<VoxelTerrain>();
    output->origin = page.origin;
    std::size_t count = 0;
    for (const auto& tile : page.tiles) {
        count += tile->faceCount;
    }
    output->faces.reserve(count);
    VoxelTextureSlots slots;
    std::vector<VoxelBox> excluded;
    for (const auto& tile : page.tiles) {
        excluded.clear();
        for (const auto& box : page.excluded) {
            if (boxesOverlap(tile->box, box)) {
                excluded.push_back(box);
            }
        }
        const auto lower = tile->box.lower;
        std::optional<std::uint32_t> common;
        for (const auto& cell : tile->cells) {
            const VoxelIndex index{lower.coordinateX + cell.offsetX, lower.coordinateY + cell.offsetY,
                                   lower.coordinateZ + cell.offsetZ};
            if (!cell.exposedFaces || cell.exposedFaces >= 64 || !containsVoxel(tile->box, index) ||
                !cell.exposureCount || cell.firstExposure > tile->exposures.size() ||
                cell.exposureCount > tile->exposures.size() - cell.firstExposure) {
                return std::unexpected("Incomplete or out-of-range surface tile cell");
            }
            if (std::ranges::any_of(excluded, [index](VoxelBox box) {
                    return containsVoxel(box, index);
                })) {
                continue;
            }
            auto slot = common;
            if (!slot) {
                const auto exposures = std::span(tile->exposures).subspan(cell.firstExposure, cell.exposureCount);
                const auto material = selectVoxelMaterial(exposures, *tile->source.material);
                if (!material) {
                    return std::unexpected(material.error());
                }
                if (!*material || !validTexture((**material).texture)) {
                    return std::unexpected("Invalid material in a flight surface tile");
                }
                slot = assignTexture(*output, slots, **material);
                if (!slot) {
                    return std::unexpected("Flight page exceeded material atlas capacity");
                }
                // Every validated nonempty subspan of a singleton has the same material input.
                if (tile->exposures.size() == 1) {
                    common = slot;
                }
            }
            addExposedFaces(*output, Voxel{index, cell.exposedFaces}, *slot);
        }
    }
    finishAtlas(*output);
    return output;
}
} // namespace

std::expected<void, std::string> prepareFlightPages(FlightTerrain& terrain,
                                                    const engine::terrainDetail::Coverage& coverage,
                                                    std::span<const FlightTile> tiles,
                                                    const engine::voxelStream::Frame* nativeFrame,
                                                    const FlightTerrain* previous) {
    std::map<VoxelIndex, FlightPage> pages;
    for (const auto& tile : tiles) {
        if (!tile || tile->source != coverage.source || !validBox(tile->box)) {
            return std::unexpected("Flight tiles must be aligned and belong to the presented coverage");
        }
        auto& page = pages[pageOrigin(tile->box.lower)];
        if (std::ranges::any_of(page.tiles, [&](const auto& existing) {
                return existing->box == tile->box;
            })) {
            return std::unexpected("Repeated flight surface tile");
        }
        page.tiles.push_back(tile);
    }
    for (auto& [origin, page] : pages) {
        page.origin = origin;
        std::ranges::sort(page.tiles, {}, [](const auto& tile) {
            return tile->box.lower;
        });
        if (nativeFrame) {
            for (const auto& entry : nativeFrame->regions) {
                const auto box = entry.product->geometry->box;
                if (std::ranges::any_of(page.tiles, [box](const auto& tile) {
                        return boxesOverlap(tile->box, box);
                    })) {
                    page.excluded.push_back(box);
                }
            }
        }
        const FlightPage* retained = nullptr;
        if (previous) {
            const auto prior = std::ranges::lower_bound(previous->pages, origin, {}, &FlightPage::origin);
            if (prior != previous->pages.end() && prior->origin == origin) {
                retained = &*prior;
                if (prior->tiles == page.tiles && prior->excluded == page.excluded) {
                    page.appearance = prior->appearance;
                }
            }
        }
        if (!page.appearance) {
            auto result = pack(page);
            if (!result) {
                return std::unexpected(result.error());
            }
            // Rebinding S01 geometry to another revision always re-evaluates S04. Reuse device
            // storage only if the resulting origin, faces, material addresses and texels agree.
            page.appearance = retained && *retained->appearance == **result ? retained->appearance : *result;
        }
        terrain.pages.push_back(std::move(page));
    }
    return {};
}
} // namespace derivean::render
