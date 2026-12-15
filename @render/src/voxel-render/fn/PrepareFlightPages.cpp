#include "voxel-render/fn/PrepareFlightPages.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "terrain-surface/fn/SurfaceVolumePoint.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-render/fn/VoxelAtlas.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>
#include <map>
#include <tuple>
#include <vector>

namespace derivean::render {
namespace {
using namespace engine::voxelGrid;
using engine::terrainDetail::surfaceEdgeVoxels;

bool validBox(VoxelBox box) {
    const auto aligned = [](std::int64_t lower, std::int64_t upper) {
        return lower % surfaceEdgeVoxels == 0 && upper - lower == surfaceEdgeVoxels;
    };
    return validGeometryBox(box) && aligned(box.lower.coordinateX, box.upper.coordinateX) &&
           aligned(box.lower.coordinateY, box.upper.coordinateY) &&
           aligned(box.lower.coordinateZ, box.upper.coordinateZ);
}

bool sameTileAppearance(const FlightTile& prior, const FlightTile& current) {
    if (prior == current) {
        return true;
    }
    if (prior->box != current->box || prior->geometry != current->geometry) {
        return false;
    }
    const auto& original = prior->source.material;
    const auto& replacement = current->source.material;
    if (original == replacement) {
        return true;
    }
    // With identical exposure areas and point ordinals, only the S04 inputs of
    // selectVoxelMaterial can change the atlas. Lighting is a draw uniform.
    const auto phases = [](const auto& entry) {
        return std::tie(entry.component, entry.solidVolumeCubicMeters, entry.liquidVolumeCubicMeters);
    };
    return std::ranges::all_of(current->geometry->exposures, [&](const auto& exposure) {
        if (exposure.point >= original->size() || exposure.point >= replacement->size()) {
            return false;
        }
        const auto& before = original->at(exposure.point);
        const auto& after = replacement->at(exposure.point);
        return before.purpose == after.purpose && before.volumeCubicMeters == after.volumeCubicMeters &&
               before.temperatureKelvin == after.temperatureKelvin &&
               std::ranges::equal(before.components, after.components, std::ranges::equal_to{}, phases, phases);
    });
}

std::expected<std::shared_ptr<const VoxelTerrain>, std::string> pack(const FlightPage& page) {
    auto output = std::make_shared<VoxelTerrain>();
    output->origin = page.origin;
    constexpr auto edge = engine::terrainDetail::surfacePageEdgeVoxels;
    output->upper = {page.origin.coordinateX + edge, page.origin.coordinateY + edge, page.origin.coordinateZ + edge};
    std::size_t count = 0;
    std::size_t textureBound = 0;
    std::size_t extraChannels = 0;
    for (const auto& tile : page.tiles) {
        count += tile->faceCount;
        extraChannels += engine::terrainDetail::surfaceExtraChannels(*tile->geometry);
        textureBound += engine::terrainDetail::surfaceTextureBound(*tile->geometry);
    }
    const bool packed = engine::terrainDetail::surfaceFaceStrideBytes(textureBound) == sizeof(std::uint32_t);
    if (packed) {
        output->pageFaces.reserve(count);
    } else {
        output->faces.reserve(count);
    }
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
        const bool shared = engine::terrainDetail::canShareSurfaceSlot(*tile->geometry);
        std::optional<std::uint32_t> common;
        for (const auto& cell : tile->geometry->cells) {
            const VoxelIndex index{lower.coordinateX + cell.offsetX, lower.coordinateY + cell.offsetY,
                                   lower.coordinateZ + cell.offsetZ};
            if (!cell.exposedFaces || cell.exposedFaces >= 64 || !containsVoxel(tile->box, index) ||
                !cell.exposureCount || cell.firstExposure > tile->geometry->exposures.size() ||
                cell.exposureCount > tile->geometry->exposures.size() - cell.firstExposure) {
                return std::unexpected("Incomplete or out-of-range surface tile cell");
            }
            if (std::ranges::any_of(excluded, [index](VoxelBox box) {
                    return containsVoxel(box, index);
                })) {
                continue;
            }
            auto slot = common;
            if (!slot) {
                const auto exposures =
                    std::span(tile->geometry->exposures).subspan(cell.firstExposure, cell.exposureCount);
                const auto material = selectVoxelMaterial(exposures, *tile->source.material);
                if (!material) {
                    return std::unexpected(material.error());
                }
                if (!*material || !validTexture((**material).texture)) {
                    return std::unexpected("Invalid material in a flight surface tile");
                }
                const auto connected = engine::terrainDetail::surfaceVolumePoints(*tile->geometry, cell);
                if (cell.volumePointPlusOne >= engine::terrainDetail::surfacePointListBit && connected.size() < 2) {
                    return std::unexpected("Incomplete flight page volume witness");
                }
                slot = assignTexture(*output, slots, **material, cell.volumePointPlusOne, connected);
                if (!slot) {
                    return std::unexpected("Flight page exceeded material atlas capacity");
                }
                if (shared) {
                    common = slot;
                }
            }
            if (!packed) {
                addExposedFaces(*output, Voxel{index, cell.exposedFaces}, *slot);
                continue;
            }
            for (std::uint32_t ordinal = 0; ordinal < 6; ++ordinal) {
                if (cell.exposedFaces & (1U << ordinal)) {
                    const auto word = engine::terrainDetail::packSurfaceFace(page.origin, index, ordinal, *slot);
                    if (!word) {
                        return std::unexpected("A flight face exceeds the selected page encoding");
                    }
                    output->pageFaces.push_back(*word);
                }
            }
        }
    }
    output->materialTextureWidth =
        engine::terrainDetail::surfaceAtlasWidth(slots.owners.size(), slots.connected.size());
    finishAtlas(*output, slots);
    if (output->materialTextureHeight !=
            engine::terrainDetail::surfaceAtlasHeight(slots.owners.size(), slots.connected.size()) ||
        output->materialTexels.size() * sizeof(float) >
            engine::terrainDetail::surfaceAtlasBytes(textureBound, extraChannels)) {
        return std::unexpected("A flight atlas exceeded the selected page allocation");
    }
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
        if (!tile || !tile->geometry || tile->source != coverage.source || !validBox(tile->box)) {
            return std::unexpected("Flight tiles must be aligned and belong to the presented coverage");
        }
        auto& page = pages[engine::terrainDetail::surfacePageOrigin(tile->box.lower)];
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
                if (prior->excluded == page.excluded &&
                    std::ranges::equal(prior->tiles, page.tiles, sameTileAppearance)) {
                    page.appearance = prior->appearance;
                }
            }
        }
        if (!page.appearance) {
            auto result = pack(page);
            if (!result) {
                return std::unexpected(result.error());
            }
            // A different S01 or S04 input requires repacking. Retain the device
            // storage only if the resulting origin, faces, material addresses and texels agree.
            page.appearance = retained && *retained->appearance == **result ? retained->appearance : *result;
        }
        terrain.pages.push_back(std::move(page));
    }
    return {};
}
} // namespace derivean::render
