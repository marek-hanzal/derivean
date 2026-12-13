#include "SimulationTestSupport.hpp"
#include "fault-history/fn/AdvectFault.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-terrain-base/schema/TerrainStencil.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/Terrain.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr double radiusMeters = 100'000.;

world::Vector3Double equator(double offsetMeters) {
    const double angle = std::numbers::pi / 4. + offsetMeters / radiusMeters;
    return {std::cos(angle), std::sin(angle), 0.};
}

// Integrate the published patch, including the interior correction. The stencil
// weights are corner integrals divided by the integral of the interior basis.
double bedVolumeCubicMeters(const world::WorldGrid& grid, const world::Terrain& terrain, std::uint32_t cell) {
    const auto& patch = terrain.base.patches.at(cell);
    const auto& weights = grid.terrainStencil->panelCorrectionWeights.at(cell % (grid.panelWidth * grid.panelWidth));
    const double weighted =
        std::inner_product(weights.begin(), weights.end(), patch.cornerThicknessMeters.begin(), patch.correctionMeters);
    return grid.cellAreasSquareMeters.at(cell) * weighted / std::accumulate(weights.begin(), weights.end(), 0.);
}

void checkTip(int& failures, const world::Terrain& terrain) {
    const auto& rift = terrain.rifts.front();
    const double halfLength = 12.;
    const double endLength = halfLength * (2. - std::numbers::pi / 2.);
    requireSimulationNear(failures, "Longitudinal area of the tapered wall",
                          (2. * rift.halfLengthMeters - rift.tipLengthMeters) * rift.overlapMeters,
                          std::numbers::pi * halfLength * 6. / 2., 1.e-11, "m²");
    // On the axis of the halfway section each 6 m void and 3 m step
    // below the local bed has half its central depth. Subtract the
    // independent bed value to isolate only the contribution of the tip.
    for (double sign : {-1., 1.}) {
        for (const double distance : {halfLength - endLength / 2., halfLength + .25}) {
            const double angle = sign * distance / radiusMeters;
            const auto direction = world::addVectors(world::scaleVector(rift.frame.axes[2], std::cos(angle)),
                                                     world::scaleVector(rift.frame.axes[1], std::sin(angle)));
            const auto column = world::terrainColumn(terrain, direction);
            const bool inside = distance < halfLength;
            requireSimulationCondition(failures, column.faultMarkerIndex.has_value() == inside,
                                       "Trace ends on both sides at the depth-limited distance");
            std::uint32_t cell{};
            const double height = world::equivalentHeightMeters(radiusMeters, column.surfaceHeightMeters);
            requireSimulationNear(failures, "Local floor below the unbroken bed",
                                  height - world::terrainBaseThicknessMeters(terrain.base, direction, cell),
                                  inside ? -4.5 : 0., 1.e-9, "m");
        }
    }
}

void checkStockLimits(int& failures) {
    constexpr double radius = 10'000.;
    world::MaterialInventory inventory{};
    inventory.grid = world::buildWorldGrid(3, std::array{9'800., 9'900., radius, 10'100.}, radius);
    const auto& grid = *inventory.grid;
    inventory.basalDisplacementsMeters.resize(grid.totalCellCount);
    inventory.surfaceDisplacementsMeters.resize(grid.totalCellCount);
    planet::FaultState faults;
    faults.markers.resize(grid.totalCellCount);
    auto& marker = faults.markers.front();
    marker.direction = {0., 0., 1.};
    marker.normal = {1., 0., 0.};
    marker.lengthMeters = 160.;
    marker.depthMeters = 100.;
    marker.response = {.openingMeters = 16., .fractured = true};
    marker.tensileFailure = true;
    if (!planet::publishTerrain(inventory, faults) || !inventory.terrain) {
        throw std::runtime_error("Cannot publish a full-depth opening inside its own stock");
    }
    const auto accepted = inventory.terrain;
    const auto floor = world::terrainColumn(*accepted, marker.direction);
    // Filling the entire reference shell consumes (R³ − (R−100)³)/(3R²)
    // equivalent metres. Invert back to the original radius within 1 pm.
    requireSimulationNear(failures, "Full-depth rift stops at displaced base", floor.surfaceHeightMeters, -100., 1.e-12,
                          "m");
    const auto host = world::locateSurfaceCell(grid, marker.direction);
    inventory.basalDisplacementsMeters.at(host) = 88.;
    marker.depthMeters = 16.;
    marker.response.verticalSlipMeters = 32.;
    marker.accumulatedSlipMeters = 32.;
    requireSimulationCondition(failures, !planet::publishTerrain(inventory, faults) && inventory.terrain == accepted,
                               "A low flank cannot replace the stock below the displaced base");
    inventory.basalDisplacementsMeters.at(host) = 0.;
    std::ranges::fill(inventory.surfaceDisplacementsMeters, 90.);
    requireSimulationCondition(failures, !planet::publishTerrain(inventory, faults) && inventory.terrain == accepted,
                               "A high flank cannot extend past the outer wall");
}

void checkRejection(int& failures, world::MaterialInventory& inventory, planet::FaultState& faults,
                    std::uint32_t source) {
    const auto accepted = inventory.terrain;
    auto& first = faults.markers.at(source);
    first.response.openingMeters *= 0.5;
    auto& last = faults.markers.back();
    last = first;
    last.depthMeters = last.lengthMeters + 1.;
    requireSimulationCondition(failures, !planet::publishTerrain(inventory, faults) && inventory.terrain == accepted,
                               "A late invalid depth cannot publish the earlier change in opening");
    last = first;
    requireSimulationCondition(failures,
                               !planet::publishTerrain(inventory, faults) && inventory.terrain == accepted &&
                                   world::hasTerrainGap(world::terrainColumn(*accepted, equator(.875))),
                               "Two coincident valid profiles fail indexing and leave the previous roof intact");
}

} // namespace

int runTerrainPublicationTests() {
    int failures{};
    checkStockLimits(failures);
    const auto grid = world::buildWorldGrid(3, std::array{99'800., 99'900., radiusMeters, 100'100.}, radiusMeters);
    if (!grid) {
        throw std::runtime_error("Cannot build the 3 x 3 panel fixture");
    }
    const auto cellsPerPanel = grid->panelWidth * grid->panelWidth;
    world::MaterialInventory inventory{};
    inventory.grid = grid;
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    const auto source = world::locateSurfaceCell(*grid, equator(-64.));
    const auto host = world::locateSurfaceCell(*grid, equator(.125));
    // Leave precisely 12 equivalent metres in the receiving shell.
    inventory.basalDisplacementsMeters.at(host) = 100. + world::radialHeightMeters(radiusMeters, -12.);
    planet::FaultState faults;
    faults.markers.resize(grid->totalCellCount);
    auto& marker = faults.markers.at(source);
    marker.direction = equator(-64.);
    marker.normal = {-marker.direction.coordinateY, marker.direction.coordinateX, 0.};
    marker.lengthMeters = 96.;
    marker.depthMeters = 16.;
    marker.response = {.openingMeters = 24., .strikeSlipMeters = 8., .verticalSlipMeters = 6., .fractured = true};
    marker.accumulatedSlipMeters = 10.;
    marker.tensileFailure = true;
    if (!planet::publishTerrain(inventory, faults) || !inventory.terrain || inventory.terrain->rifts.size() != 1) {
        throw std::runtime_error("Cannot publish the initial contact 64 m before the seam");
    }
    const auto original = inventory.terrain;
    planet::advectFault(marker, {0., 0., 64.125 / radiusMeters});
    if (!planet::publishTerrain(inventory, faults) || !inventory.terrain) {
        throw std::runtime_error("Cannot republish the contact on the next panel");
    }
    const auto& terrain = *inventory.terrain;
    requireSimulationCondition(
        failures,
        source / cellsPerPanel != host / cellsPerPanel && world::locateSurfaceCell(*grid, marker.direction) == host &&
            terrain.rifts.size() == 1 && terrain.rifts.front().frame.axes[2] == marker.direction &&
            std::abs(terrain.rifts.front().overlapMeters - 6.) < 1.e-13 && original->rifts.front().overlapMeters == 10.,
        "The new 12 m host limits the 16 m wall after a 6 m throw");
    // Half widths 0.375 and 1.125 m leave half of the 6 m overlap under
    // both roofs at 0.75 m. Allow 0.25 nm in the projection times the slope 8.
    for (double offsetMeters : {-.625, .875}) {
        const auto direction = equator(offsetMeters);
        const bool low = offsetMeters < 0.;
        const auto column = world::terrainColumn(terrain, direction);
        requireSimulationCondition(failures,
                                   world::locateSurfaceCell(*grid, direction) == (low ? source : host) &&
                                       !world::terrainColumn(*original, direction).faultMarkerIndex &&
                                       column.faultMarkerIndex == source,
                                   "The sampled roof follows the original marker across the seam");
        requireSimulationNear(failures, low ? "Clearance 0.75 m on the low side" : "Clearance 0.75 m on the high side",
                              world::equivalentHeightMeters(radiusMeters, column.ceilingHeightMeters) -
                                  world::equivalentHeightMeters(radiusMeters, column.floorHeightMeters),
                              3., 2.e-9, "m");
    }
    checkTip(failures, terrain);
    // The low side loses 27 k² minus the part beyond the seam at x=−1/8 m.
    // The signed transfer on the constant part is −25.875 m². On one tip
    // integrate over scale k from 0 to 1. Up to k=1/3 the low triangle and
    // roof contribute −(2.375/36)(18.375 k−1/8)₊² − 4(1.125 k−1/8)₊².
    // Above k=1/3 integrate −27 k² + 1.125 k. Together this gives −11171/1323 m².
    // Treating the seam as straight costs under 1e−6 m³ at this radius.
    constexpr double tipFraction = 2. - std::numbers::pi / 2.;
    constexpr double deficit = 24. * ((1. - tipFraction) * 25.875 + tipFraction * 11171. / 1323.);
    requireSimulationNear(failures, "Low panel bed restores the deficit", bedVolumeCubicMeters(*grid, terrain, source),
                          deficit, 1.e-6, "m³");
    requireSimulationNear(failures, "High panel bed removes the surplus", bedVolumeCubicMeters(*grid, terrain, host),
                          -deficit, 1.e-6, "m³");
    checkRejection(failures, inventory, faults, source);
    faults.markers.assign(grid->totalCellCount, {});
    inventory.basalDisplacementsMeters.at(host) = 0.;
    requireSimulationCondition(failures, planet::publishTerrain(inventory, faults) && !inventory.terrain,
                               "Returning both boundaries to rest without fractures clears the previous profile");
    return failures;
}

} // namespace derivean::simulation::test
