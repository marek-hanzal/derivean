#include "flight-coverage/fn/ProjectCoverage.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"

namespace derivean::render::flightCoverage {
namespace {
constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
constexpr auto voxel = engine::voxelGrid::VoxelEdgeMeters;

using Viewport = engine::camera::FlightViewport;

bool chargeBounds(CoverageGrid& grid, std::size_t count) {
    if (count > grid.budget.maximumNativeBounds - grid.plan.nativeBounds) {
        grid.plan.incompleteScan = true;
        grid.plan.budgetExceeded = true;
        return false;
    }
    grid.plan.nativeBounds += count;
    return true;
}

void maskUnresolved(CoverageGrid& grid, Viewport bounds) {
    grid.plan.budgetExceeded = true;
    excludeBounds(grid, bounds);
}

// Only the atlas crop can overwrite native shading. A departed tile has no
// crop and is replayed in full. Charge every map entry examined, including gaps.
bool visitNative(CoverageGrid& grid, Viewport bounds, bool probe) {
    const auto left = bounds.leftPixels / edge;
    const auto right = (bounds.leftPixels + bounds.widthPixels - 1) / edge;
    const auto first = bounds.topPixels / edge * grid.columns + left;
    const auto last = (bounds.topPixels + bounds.heightPixels - 1) / edge * grid.columns + right;
    auto candidate = grid.tiles.lower_bound(first);
    while (candidate != grid.tiles.end() && candidate->first <= last) {
        if (grid.plan.tileVisits == grid.visitLimit) {
            maskUnresolved(grid, bounds);
            return false;
        }
        ++grid.plan.tileVisits;
        const auto column = candidate->first % grid.columns;
        if (column < left || column > right) {
            const auto row = candidate->first / grid.columns + (column > right);
            candidate = grid.tiles.lower_bound(row * grid.columns + left);
            continue;
        }
        const auto& crop = candidate->second.footprint;
        if (crop.widthPixels && (crop.leftPixels >= bounds.leftPixels + bounds.widthPixels ||
                                 crop.topPixels >= bounds.topPixels + bounds.heightPixels ||
                                 bounds.leftPixels >= crop.leftPixels + crop.widthPixels ||
                                 bounds.topPixels >= crop.topPixels + crop.heightPixels)) {
            ++candidate;
            continue;
        }
        if (probe) {
            return true;
        }
        grid.plan.nativeExcludedTiles.push_back(candidate->first);
        candidate = grid.tiles.erase(candidate);
    }
    return false;
}

void excludeBox(CoverageGrid& grid, const FlightPassCamera& camera, world::SpaceBox relative) {
    if (const auto bounds = projectBox(grid.plan.view.viewport, camera, relative)) {
        visitNative(grid, *bounds, false);
    }
}

// Match FlightPage.vert and VoxelCorner. The prepared buffers have already
// dropped cells owned by the local collision window, in either stride.
world::SpaceBox pageFace(const VoxelTerrain& page, std::size_t index) {
    VoxelFaceInstance face;
    if (page.pageFaces.empty()) {
        face = page.faces[index];
    } else {
        const auto word = page.pageFaces[index];
        const auto coordinate = [word](unsigned shift) {
            return static_cast<float>((word >> shift) & 63U) * static_cast<float>(voxel);
        };
        face = {{coordinate(0), coordinate(6), coordinate(12)}, word >> 18U};
    }
    const auto [left, near, bottom] = face.lowerCornerMeters;
    world::SpaceBox box{{left, near, bottom}, {left + voxel, near + voxel, bottom + voxel}};
    const auto ordinal = face.faceAndMaterial & 7U;
    if (ordinal < 6) {
        const auto axis = world::coordinateAxes[ordinal / 2];
        if (ordinal & 1U) {
            box.lowerMeters.*axis = box.upperMeters.*axis;
        } else {
            box.upperMeters.*axis = box.lowerMeters.*axis;
        }
    }
    return box;
}
} // namespace

// Four signed corners per excluded rectangle. Prefix sums below take O(grid tiles)
// regardless of how many projected native boxes cover the same foreground.
void excludeBounds(CoverageGrid& grid, engine::camera::FlightViewport bounds) {
    const auto rows = (grid.plan.view.viewport.heightPixels - 1) / edge + 1;
    const auto stride = grid.columns + 1;
    if (grid.excluded.empty()) {
        grid.excluded.resize(stride * (rows + 1));
    }
    const auto left = bounds.leftPixels / edge;
    const auto right = (bounds.leftPixels + bounds.widthPixels - 1) / edge + 1;
    const auto top = (bounds.topPixels / edge) * stride;
    const auto bottom = ((bounds.topPixels + bounds.heightPixels - 1) / edge + 1) * stride;
    ++grid.excluded[top + left];
    --grid.excluded[top + right];
    --grid.excluded[bottom + left];
    ++grid.excluded[bottom + right];
}

void applyBudgetExclusions(CoverageGrid& grid) {
    if (grid.excluded.empty()) {
        return;
    }
    const auto stride = grid.columns + 1;
    const auto rows = (grid.plan.view.viewport.heightPixels - 1) / edge + 1;
    auto candidate = grid.tiles.begin();
    for (std::size_t row = 0; row < rows && candidate != grid.tiles.end(); ++row) {
        int count = 0;
        for (std::size_t column = 0; column < grid.columns && candidate != grid.tiles.end(); ++column) {
            const auto index = row * stride + column;
            count += grid.excluded[index];
            grid.excluded[index] = count + (row ? grid.excluded[index - stride] : 0);
            if (candidate->first != row * grid.columns + column) {
                continue;
            }
            if (grid.excluded[index] > 0) {
                grid.plan.budgetExcludedTiles.push_back(candidate->first);
                candidate = grid.tiles.erase(candidate);
            } else {
                ++candidate;
            }
        }
    }
    grid.excluded.clear();
}

std::expected<void, std::string> excludeNative(CoverageGrid& grid, const FlightTerrain& terrain) {
    const auto& view = grid.plan.view;
    // Reserve all page broad bounds before a single page can spend the
    // remaining projections. Exhaustion on its faces masks only that page.
    if (!chargeBounds(grid, terrain.pages.size())) {
        return {};
    }
    if (terrain.native && faceCount(*terrain.native)) {
        const auto& local = *terrain.native;
        const auto camera = flightPassCamera(view, engine::voxelGrid::voxelCornerMeters(local.origin));
        if (!camera || !local.pageFaces.empty()) {
            return std::unexpected("Invalid local flight coverage geometry");
        }
        // Face instances for one local voxel are contiguous. Its closed cube encloses
        // every rasterized face, including a candidate later rejected by the depth tests.
        for (std::size_t index = 0; index < local.faces.size(); ++index) {
            const auto& corner = local.faces[index].lowerCornerMeters;
            if (index && corner == local.faces[index - 1].lowerCornerMeters) {
                continue;
            }
            if (!chargeBounds(grid, 1)) {
                return {};
            }
            const auto [left, near, bottom] = corner;
            excludeBox(grid, *camera, {{left, near, bottom}, {left + voxel, near + voxel, bottom + voxel}});
        }
    }
    // Both PrepareFlightPages encodings are confined to the same aligned 64-voxel page.
    // Use the appearance anchor consumed by the shader even when native holes were removed.
    constexpr double side = engine::terrainDetail::surfacePageEdgeVoxels * voxel;
    for (const auto& page : terrain.pages) {
        if (!page.appearance) {
            return std::unexpected("Missing flight coverage page");
        }
        if (!faceCount(*page.appearance)) {
            continue;
        }
        const auto camera = flightPassCamera(view, engine::voxelGrid::voxelCornerMeters(page.appearance->origin));
        if (!camera) {
            return std::unexpected("Invalid flight coverage page anchor");
        }
        const auto bounds = projectBox(view.viewport, *camera, {{}, {side, side, side}});
        if (!bounds || !visitNative(grid, *bounds, true)) {
            continue;
        }
        const auto count = faceCount(*page.appearance);
        if (count > grid.budget.maximumNativeBounds - grid.plan.nativeBounds) {
            maskUnresolved(grid, *bounds);
            continue;
        }
        for (std::size_t index = 0; index < count && !grid.tiles.empty(); ++index) {
            ++grid.plan.nativeBounds;
            excludeBox(grid, *camera, pageFace(*page.appearance, index));
        }
    }
    return {};
}
} // namespace derivean::render::flightCoverage
