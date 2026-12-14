#include "flight-coverage/fn/ProjectCoverage.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"

namespace derivean::render::flightCoverage {
namespace {
constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
constexpr auto voxel = engine::voxelGrid::VoxelEdgeMeters;

bool chargeBound(CoverageGrid& grid) {
    if (grid.plan.nativeBounds == grid.budget.maximumNativeBounds) {
        grid.plan.incompleteScan = true;
        grid.plan.budgetExceeded = true;
        return false;
    }
    ++grid.plan.nativeBounds;
    return true;
}

void excludeBox(CoverageGrid& grid, const FlightPassCamera& camera, world::SpaceBox relative) {
    if (const auto bounds = projectBox(grid.plan.view.viewport, camera, relative)) {
        excludeBounds(grid, *bounds);
    }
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

void applyExclusions(CoverageGrid& grid, bool native) {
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
                auto& excluded = native ? grid.plan.nativeExcludedTiles : grid.plan.budgetExcludedTiles;
                excluded.push_back(candidate->first);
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
            if (!chargeBound(grid)) {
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
        if (!chargeBound(grid)) {
            return {};
        }
        const auto camera = flightPassCamera(view, engine::voxelGrid::voxelCornerMeters(page.appearance->origin));
        if (!camera) {
            return std::unexpected("Invalid flight coverage page anchor");
        }
        excludeBox(grid, *camera, {{}, {side, side, side}});
    }
    return {};
}
} // namespace derivean::render::flightCoverage
