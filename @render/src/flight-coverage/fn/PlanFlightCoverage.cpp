#include "flight-coverage/fn/PlanFlightCoverage.hpp"
#include "flight-coverage/fn/ClassifySupport.hpp"
#include "flight-coverage/fn/ProjectCoverage.hpp"
#include "flight-coverage/fn/TileSupport.hpp"
#include "flight-coverage/fn/VisitTiles.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include <algorithm>
#include <array>
#include <limits>
#include <new>
#include <tuple>

namespace derivean::render {
namespace {
using namespace flightCoverage;
constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
constexpr auto scale = FlightCoverageBudget::samplesPerAxis;

// Only the physical ray bundle determines whether screen footprints persist.
// A floating origin and navigation controls can change without moving any ray.
auto projection(const engine::camera::FlightView& view) {
    return std::tie(view.eyeMeters, view.forward, view.right, view.up, view.viewport, view.tangentHalfVertical,
                    view.nearMeters, view.farMeters);
}

// Keep the full request across a pause. A later native page can expose a
// gap inside an apparently solid current envelope, even without camera motion.
void requestDeparture(CoverageGrid& grid, std::size_t index, engine::camera::FlightViewport prior) {
    grid.plan.departedTiles.push_back(prior);
    if (grid.plan.tileVisits == grid.visitLimit) {
        grid.plan.budgetExceeded = true;
        grid.plan.budgetExcludedTiles.push_back(index);
        return;
    }
    ++grid.plan.tileVisits;
    // Native exclusion removes the same pixels from both masks. A subset of
    // current support stays covered even when the envelope later splits.
    auto entry = grid.tiles.lower_bound(index);
    if (entry != grid.tiles.end() && entry->first == index && !entry->second.departed) {
        const auto [left, top, width, height] = prior;
        const auto mask = columnsInTile(left % edge, width);
        const auto first = entry->second.support.begin() + top % edge;
        if (std::all_of(first, first + height, [mask](auto row) {
                return (row & mask) == mask;
            })) {
            return;
        }
        ++entry;
    }
    // Multiple published pieces share one history mask. Only its set bits
    // can become crops, even when the new frame has no native geometry.
    if (entry == grid.tiles.end() || entry->first != index) {
        entry = grid.tiles.emplace_hint(entry, index, CoverageTile{});
        entry->second.departed = true;
    } else {
        entry->second.split = true;
    }
    includeSupport(entry->second, prior);
}

void addDepartures(CoverageGrid& grid, const FlightCoveragePlan* previous) {
    auto& plan = grid.plan;
    if (!previous || previous->view.revision.runIdentity != plan.view.revision.runIdentity ||
        previous->view.revision.revision > plan.view.revision.revision) {
        return;
    }
    if (projection(previous->view) != projection(plan.view)) {
        return;
    }
    // Only the preceding footprint can request a re-evaluation. On pause keep that
    // request unchanged. Never reuse sample values, geometry, owners or region indices.
    const auto& prior =
        previous->view.revision == plan.view.revision ? previous->departedTiles : previous->currentTiles;
    const auto& viewport = plan.view.viewport;
    for (const auto crop : prior) {
        const auto [left, top, width, height] = crop;
        if (!width || !height || left >= viewport.widthPixels || top >= viewport.heightPixels ||
            width > std::min(edge - left % edge, viewport.widthPixels - left) ||
            height > std::min(edge - top % edge, viewport.heightPixels - top)) {
            continue;
        }
        requestDeparture(grid, top / edge * grid.columns + left / edge, crop);
    }
}

void publish(CoverageGrid& grid) {
    auto& plan = grid.plan;
    const auto& budget = grid.budget;
    const auto viewport = plan.view.viewport;
    const auto columns = budget.atlasWidthPixels / scale;
    const auto rows = budget.atlasHeightPixels / scale;
    // One open shelf per integer height avoids charging a full 16x16 tile to a
    // one-pixel feature. Give unresolved bodies priority over narrow facets
    // of resolved surfaces and departed footprints. The input map gives each category deterministic ties.
    std::array<std::uint32_t, edge + 1> shelfTop{}, shelfUsed{};
    shelfUsed.fill(columns);
    std::uint32_t usedRows = 0;
    for (unsigned priority = 0; priority < 4; ++priority) {
        for (auto& [index, tile] : grid.tiles) {
            const unsigned category = tile.narrow ? 0 : tile.small ? 1 : tile.departed ? 3 : 2;
            if (priority != category || tile.regions.empty()) {
                // A departed tile with no new matter is already clear in the base pass.
                continue;
            }
            const auto [left, top, width, height] = tile.footprint;
            const bool newShelf = width > columns - shelfUsed[height];
            if (width > columns || (newShelf && height > rows - usedRows) ||
                tile.regions.size() > budget.maximumRegionDraws - plan.regionDraws ||
                tile.triangles > budget.maximumTriangleDraws - plan.triangleDraws) {
                plan.budgetExceeded = true;
                plan.budgetExcludedTiles.push_back(index);
                continue;
            }
            if (newShelf) {
                shelfTop[height] = usedRows;
                usedRows += height;
                shelfUsed[height] = 0;
            }
            const auto atlasLeft = shelfUsed[height] * scale;
            const auto atlasTop = shelfTop[height] * scale;
            shelfUsed[height] += width;
            if (!tile.departed) {
                plan.currentTiles.push_back(tile.footprint);
            }
            std::ranges::sort(tile.regions);
            plan.rectangles.push_back({{viewport.leftPixels + left, viewport.topPixels + top, width, height},
                                       {atlasLeft, atlasTop, width * scale, height * scale},
                                       std::move(tile.regions)});
            plan.regionDraws += plan.rectangles.back().regionIndices.size();
            plan.triangleDraws += tile.triangles;
            plan.samples += width * height * scale * scale;
        }
    }
}
} // namespace

std::expected<FlightCoveragePlan, std::string> planFlightCoverage(const engine::camera::FlightView& view,
                                                                  const FlightTerrain& terrain,
                                                                  const FlightCoverageBudget& budget,
                                                                  const FlightCoveragePlan* previous) try {
    using namespace flightCoverage;
    const auto [left, top, width, height] = view.viewport;
    constexpr auto maximum = std::numeric_limits<std::uint32_t>::max();
    if (view.revision != terrain.revision || !width || !height || left > maximum - width || top > maximum - height ||
        !flightPassCamera(view, view.eyeMeters)) {
        return std::unexpected("Flight coverage requires a matching view and drawable viewport");
    }
    FlightCoveragePlan plan{};
    plan.view = view;
    const std::size_t columns = (width - 1) / edge + 1;
    const auto rows = (height - 1) / edge + 1;
    if (columns > budget.maximumGridTiles / rows) {
        plan.incompleteScan = plan.budgetExceeded = true;
        return plan;
    }
    CoverageGrid grid{budget, plan, columns, budget.maximumTileVisits / 2, {}, {}};
    std::vector<ProjectedRegion> regions;
    std::vector<ProjectedTriangle> triangles;
    if (auto result = projectCoverage(grid, terrain, regions, triangles); !result) {
        return std::unexpected(result.error());
    }
    classifySupport(terrain, regions, triangles);
    // Reserve half the visits for proving complete overlap. Every unswept
    // region is masked locally via its conservative bound, even on exhaustion.
    for (const auto& region : regions) {
        if (!region.count) {
            continue;
        }
        selectTiles(grid, std::span(triangles).subspan(region.first, region.count));
        if (plan.tileVisits >= grid.visitLimit) {
            plan.selectionLimited = plan.budgetExceeded = true;
            break;
        }
    }
    addDepartures(grid, previous);
    grid.visitLimit = budget.maximumTileVisits;
    applyBudgetExclusions(grid);
    if (!grid.tiles.empty() && (terrain.native || !terrain.pages.empty())) {
        if (auto result = excludeNative(grid, terrain); !result) {
            return std::unexpected(result.error());
        }
        if (plan.incompleteScan) {
            plan.departedTiles.clear();
            return plan;
        }
        applyBudgetExclusions(grid);
    }
    splitSupport(grid);
    for (const auto& region : regions) {
        if (!region.count) {
            continue;
        }
        bindRegions(grid, std::span(triangles).subspan(region.first, region.count));
        if (plan.tileVisits >= grid.visitLimit) {
            plan.unscannedRegions.push_back(region.index);
            plan.budgetExceeded = true;
            excludeBounds(grid, region.bounds);
        }
    }
    applyBudgetExclusions(grid);
    publish(grid);
    return plan;
} catch (const std::bad_alloc&) {
    return std::unexpected("Unable to allocate flight coverage plan");
}
} // namespace derivean::render
