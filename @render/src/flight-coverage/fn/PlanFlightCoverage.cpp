#include "flight-coverage/fn/PlanFlightCoverage.hpp"
#include "camera/fn/SameFlightPose.hpp"
#include "flight-coverage/fn/ProjectCoverage.hpp"
#include "flight-coverage/schema/ProjectedRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include <algorithm>
#include <array>
#include <limits>
#include <new>

namespace derivean::render {
namespace {
using namespace flightCoverage;
constexpr auto edge = FlightCoverageBudget::tileEdgePixels;
constexpr auto scale = FlightCoverageBudget::samplesPerAxis;

void history(FlightCoveragePlan& plan, const FlightCoveragePlan* previous, Tiles& tiles, std::size_t limit) {
    const auto& view = plan.view;
    if (!previous || !sameFlightPose(previous->view, view)) {
        return;
    }
    const auto& prior = previous->view;
    if (prior.revision.revision > view.revision.revision || prior.up != view.up || prior.viewport != view.viewport ||
        prior.nearMeters != view.nearMeters || prior.farMeters != view.farMeters ||
        prior.tangentHalfVertical != view.tangentHalfVertical) {
        return;
    }
    // Keep only the immediate predecessor, including during a pause. The expanded
    // rectangle never becomes the next current footprint.
    const auto& requests = prior.revision == view.revision ? previous->departedTiles : previous->currentTiles;
    const auto& viewport = view.viewport;
    const auto columns = (viewport.widthPixels - 1) / edge + 1;
    for (const auto crop : requests) {
        const auto [left, top, width, height] = crop;
        if (!width || !height || left >= viewport.widthPixels || top >= viewport.heightPixels ||
            width > std::min(edge - left % edge, viewport.widthPixels - left) ||
            height > std::min(edge - top % edge, viewport.heightPixels - top)) {
            continue;
        }
        plan.departedTiles.push_back(crop);
        if (plan.tileVisits < limit) {
            ++plan.tileVisits;
            extend(tiles[top / edge * columns + left / edge].crop, crop);
        } else {
            plan.budgetExceeded = true;
        }
    }
}

void publish(FlightCoveragePlan& plan, const FlightCoverageBudget& budget, const Tiles& tiles,
             const std::vector<ProjectedRegion>& regions) {
    const auto columns = budget.atlasWidthPixels / scale, rows = budget.atlasHeightPixels / scale;
    std::array<unsigned, edge + 1> shelfTop{}, shelfUsed{};
    shelfUsed.fill(columns);
    unsigned usedRows = 0;
    for (unsigned priority = 0; priority < 3; ++priority) {
        for (const auto& [index, tile] : tiles) {
            if ((tile.small ? 0U : tile.current.widthPixels ? 1U : 2U) != priority) {
                continue;
            }
            const auto [left, top, width, height] = tile.crop;
            const bool newShelf = width > columns - shelfUsed[height];
            if (width > columns || (newShelf && height > rows - usedRows) ||
                regions.size() > budget.maximumTileVisits - plan.tileVisits) {
                plan.budgetExceeded = true;
                plan.budgetExcludedTiles.push_back(index);
                continue;
            }
            // Charge a full proof up front. Never replay a partial set of buffers.
            plan.tileVisits += regions.size();
            std::vector<std::size_t> sources;
            std::size_t triangles = 0;
            for (const auto& region : regions) {
                const auto [first, upper, span, lines] = region.bounds;
                if (left < first + span && top < upper + lines && first < left + width && upper < top + height) {
                    if (!region.count) {
                        plan.budgetExcludedTiles.push_back(index);
                        sources.clear();
                        break;
                    }
                    sources.push_back(region.index);
                    triangles += region.count;
                }
            }
            if (sources.empty()) {
                continue;
            }
            if (sources.size() > budget.maximumRegionDraws - plan.regionDraws ||
                triangles > budget.maximumTriangleDraws - plan.triangleDraws) {
                plan.budgetExceeded = true;
                plan.budgetExcludedTiles.push_back(index);
                continue;
            }
            if (newShelf) {
                shelfTop[height] = usedRows;
                usedRows += height;
                shelfUsed[height] = 0;
            }
            if (tile.current.widthPixels) {
                plan.currentTiles.push_back(tile.current);
            }
            plan.triangleDraws += triangles;
            plan.regionDraws += sources.size();
            plan.samples += width * height * scale * scale;
            plan.rectangles.push_back(
                {{plan.view.viewport.leftPixels + left, plan.view.viewport.topPixels + top, width, height},
                 {shelfUsed[height] * scale, shelfTop[height] * scale, width * scale, height * scale},
                 std::move(sources)});
            shelfUsed[height] += width;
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
    if (width > std::numeric_limits<int>::max() || height > std::numeric_limits<int>::max() ||
        view.revision != terrain.revision || terrain.regions.size() > maximumFlightBuffers || !width || !height ||
        left > maximum - width || top > maximum - height || !flightPassCamera(view, view.eyeMeters)) {
        return std::unexpected("Flight coverage requires a matching view and drawable viewport");
    }
    FlightCoveragePlan plan{};
    plan.view = view;
    if ((width - 1) / edge + 1 > budget.maximumGridTiles / ((height - 1) / edge + 1)) {
        plan.incompleteScan = plan.budgetExceeded = true;
        return plan;
    }
    auto projection = engine::terrainDetail::visibility(view);
    if (!projection) {
        return std::unexpected(projection.error());
    }
    // Surface requests pad every plane by a voxel diagonal. For S01 use the actual frustum,
    // including the positive near distance, before dividing by depth.
    const double padding = projection->planes.front().offsetMeters;
    for (auto& plane : projection->planes) {
        plane.offsetMeters -= padding;
    }
    Tiles tiles;
    std::vector<ProjectedRegion> regions;
    // Reserve half of the CPU visits for proving complete overlap.
    const auto limit = budget.maximumTileVisits / 2;
    for (std::size_t index = 0; index < terrain.regions.size(); ++index) {
        const auto& region = terrain.regions[index];
        if (!region || !region->source || region->triangles.size() != region->source->triangles.size() ||
            region->triangles.empty()) {
            return std::unexpected("Incomplete flight coverage geometry");
        }
        const auto& source = *region->source;
        const auto camera = flightPassCamera(view, source.originMeters);
        if (!camera) {
            return std::unexpected("Invalid flight coverage projection");
        }
        const auto bounds = projectBox(view.viewport, *camera, world::relativeBox(source.bounds, source.originMeters));
        if (!bounds) {
            continue;
        }
        if (source.triangles.size() > budget.maximumSourceTriangles - plan.sourceTriangles) {
            plan.budgetExceeded = true;
            plan.unscannedRegions.push_back(index);
            regions.push_back({index, *bounds, 0});
            continue;
        }
        plan.sourceTriangles += source.triangles.size();
        const auto count =
            requiresEyeCoordinates(view, source) ? clipFlightRegion(view, *region).size() : region->triangles.size();
        if (!count) {
            continue;
        }
        regions.push_back({index, *bounds, count});
        for (const auto& triangle : source.triangles) {
            if (plan.tileVisits == limit) {
                plan.budgetExceeded = true;
                break;
            }
            selectCoverage(triangle, *projection, plan, tiles, limit);
        }
    }
    history(plan, previous, tiles, limit);
    publish(plan, budget, tiles, regions);
    return plan;
} catch (const std::bad_alloc&) {
    return std::unexpected("Unable to allocate flight coverage plan");
}
} // namespace derivean::render
