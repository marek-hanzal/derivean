#include "SimulationTestSupport.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "magma-contact/fn/MagmaContacts.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "terrain-publication/fn/PublishTerrain.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/schema/Terrain.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/fn/ProbeVoxel.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace world;
constexpr double radiusMeters = planet::planetReferenceRadiusMeters;
constexpr Vector3Double axis{0., 0., 1.};

MaterialInventory makeColumn() {
    const auto grid = buildWorldGrid(3, planet::referenceRadiiMeters, radiusMeters);
    auto inventory = makeInventory(grid, {{{"silicate", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    const auto cell = locateSurfaceCell(*grid, axis);
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    inventory.basalDisplacementsMeters[cell] = 23'326.;
    for (unsigned layer : {2, 3}) {
        const auto address = columnAddress(*grid, grid->transitionIntervals + layer, cell);
        const MaterialContribution rock{{"silicate", 1}, {makeBalance(1.e20, 1.e26).value(), 0, 0, address}};
        if (!assignMaterial(inventory, address, std::array{rock})) {
            throw std::runtime_error("Cannot assign the radial stocks");
        }
    }
    if (!assignMaterial(inventory, columnAddress(*grid, grid->transitionIntervals + 4, cell), {})) {
        throw std::runtime_error("Cannot assign the exterior");
    }
    return inventory;
}

void checkCut(int& failures, const MaterialInventory& inventory, const planet::MagmaContact& contact, bool atSource) {
    const auto& grid = *inventory.grid;
    const auto height = atSource ? contact.sourceHeightMeters : contact.outletHeightMeters;
    const auto sample = sampleMaterial(inventory, {}, probeCube(grid, contact.direction, -height)).value();
    if (sample.contacts.size() != 1) {
        throw std::runtime_error("Expected one contact in the 12.5 cm radial cut");
    }
    const auto& polygon = sample.contacts.front();
    const auto& first = sample.components.at(polygon.firstComponent);
    const auto& second = sample.components.at(polygon.secondComponent);
    const bool outward = first.boundarySquareMeters[4] > 0.;
    const auto& lower = outward ? first : second;
    const auto& upper = outward ? second : first;
    const auto stock = [&](const MaterialComponent& component, unsigned layer) {
        const auto address = columnAddress(grid, grid.transitionIntervals + layer, contact.cellIndex);
        return sample.shares.at(component.share).region.owners == std::vector{PortionAddress{address, 0}};
    };
    requireSimulationCondition(
        failures,
        first.share == polygon.first && second.share == polygon.second && lower.boundarySquareMeters[4] > 0. &&
            upper.boundarySquareMeters[5] > 0. && stock(lower, atSource ? 2 : 3) &&
            (atSource ? stock(upper, 3) : sample.shares.at(upper.share).region.state == MaterialState::Empty),
        "Cut joins the radial source to its host or the host to the exterior");
    // A flat floor and a concentric face both project onto the whole
    // voxel face. Allow the relative 1e-9 closure budget of sampleMaterial.
    constexpr double faceArea = voxelEdgeMeters * voxelEdgeMeters;
    const double projection = computeDotProduct(polygon.areaVectorSquareMeters, contact.direction);
    requireSimulationNear(failures, atSource ? "Basal projection" : "Floor projection",
                          outward ? projection : -projection, faceArea, 1.e-9 * faceArea, "m²");
}

bool openToExterior(const MaterialInventory& inventory, const planet::MagmaContact& contact) {
    // Overlap each voxel by a quarter edge from the floor cut to above the
    // higher lip (2 + 5/12 equivalent metres above the bed).
    for (double height = contact.outletHeightMeters; height < 3.;) {
        height += .75 * voxelEdgeMeters;
        const auto sample = sampleMaterial(inventory, {}, probeCube(*inventory.grid, contact.direction, -height));
        if (!sample || sample->components.size() != 1 || sample->shares.front().region.state != MaterialState::Empty ||
            !hasPassage(*sample, 0, 4, 5)) {
            return false;
        }
    }
    return true;
}

} // namespace

int runMagmaContactTests() {
    int failures{};
    auto inventory = makeColumn();
    const auto& grid = *inventory.grid;
    planet::FaultState faults;
    std::vector<planet::MagmaContact> contacts(1);
    const auto collect = [&] {
        return planet::collectMagmaContacts(grid, inventory.surfaceDisplacementsMeters,
                                            inventory.basalDisplacementsMeters, faults, contacts);
    };
    requireSimulationCondition(failures, collect() && contacts.empty(), "Empty fault field clears the previous result");
    faults.markers.resize(grid.totalCellCount);
    requireSimulationCondition(failures, collect() && contacts.empty(), "Unbroken material has no outlets");
    auto& marker = faults.markers.at(3);
    marker = {.direction = axis,
              .normal = {1., 0., 0.},
              .response = {.openingMeters = 16., .verticalSlipMeters = 4., .fractured = true},
              .lengthMeters = 64.,
              .depthMeters = 8.,
              .accumulatedSlipMeters = 4.,
              .tensileFailure = true};
    if (!collect() || contacts.size() != 1 || !planet::publishTerrain(inventory, faults)) {
        throw std::runtime_error("Cannot resolve the 64 m gauge");
    }
    const auto open = contacts.front();
    requireSimulationCondition(
        failures,
        open.markerIndex == 3 && open.direction == axis && open.cellIndex == locateSurfaceCell(grid, axis) &&
            open.sourceHeightMeters == 23'326. - radiusMeters / 64. && open.mouthWidthMeters == .5,
        "Moved marker uses host displacement and the 0.5 m mouth after 4 m throw");
    // Invert q by h = q - q²/R. At |q| <= 6 m the next term is below 10 pm.
    requireSimulationNear(failures, "Exposed floor", open.outletHeightMeters, -6. - 36. / radiusMeters, 1.e-11, "m");
    checkCut(failures, inventory, open, true);
    checkCut(failures, inventory, open, false);
    requireSimulationCondition(failures, openToExterior(inventory, open),
                               "Connected empty voxels from floor past both lips");

    marker.response.openingMeters = 0.;
    requireSimulationCondition(failures, collect() && contacts.size() == 1 && contacts.front().mouthWidthMeters == 0.,
                               "Closure leaves a solid step despite a previously published open floor");
    requireSimulationNear(failures, "Closed positive flank", contacts.at(0).outletHeightMeters, 2. - 4. / radiusMeters,
                          1.e-11, "m");
    marker.response.openingMeters = 16.;
    marker.response.verticalSlipMeters = -8.;
    requireSimulationCondition(failures, collect() && contacts.at(0).mouthWidthMeters == 0.,
                               "Loss of vertical overlap seals a separated contact");
    requireSimulationNear(failures, "Closed negative flank", contacts.at(0).outletHeightMeters,
                          -4. - 16. / radiusMeters, 1.e-11, "m");

    marker.response.verticalSlipMeters = 0.;
    marker.response.openingMeters = .25;
    requireSimulationCondition(failures,
                               collect() && contacts.at(0).mouthWidthMeters == voxelEdgeMeters / 4. &&
                                   planet::publishTerrain(inventory, faults),
                               "A 31.25 mm aperture survives below voxel size");
    const auto slot = sampleMaterial(inventory, {}, probeCube(grid, axis, 4.)).value();
    const auto empty = std::ranges::find_if(slot.shares, [](const auto& share) {
        return share.region.state == MaterialState::Empty;
    });
    requireSimulationCondition(failures,
                               empty != slot.shares.end() && hasPassage(slot, empty - slot.shares.begin(), 4, 5),
                               "Subvoxel void reaches both radial faces of a 12.5 cm cube");

    // An admissible roundoff in the normal puts the represented ray under
    // a roof, halfway between the mouth and base of a nanometre slot.
    marker.normal.coordinateZ = projectionRoundoff / 2.;
    marker.response.openingMeters = 16. * radiusMeters * projectionRoundoff;
    marker.response.verticalSlipMeters = 4.;
    requireSimulationCondition(
        failures, collect() && contacts.at(0).mouthWidthMeters == 0. && planet::publishTerrain(inventory, faults),
        "Unresolved outlet blocks only its path");
    const auto roof = terrainColumn(*inventory.terrain, axis);
    requireSimulationCondition(failures,
                               hasTerrainGap(roof) && contacts.at(0).outletHeightMeters == roof.floorHeightMeters,
                               "The first free cut stops below the roof");
    marker.response.verticalSlipMeters = 0.;
    marker.response.openingMeters = 4. * radiusMeters * projectionRoundoff;
    requireSimulationCondition(failures,
                               collect() && contacts.at(0).mouthWidthMeters == 0. &&
                                   planet::publishTerrain(inventory, faults) &&
                                   !hasTerrainGap(terrainColumn(*inventory.terrain, axis)),
                               "A gap-free ray exactly on a parallel wall does not prove access");

    marker.normal.coordinateZ = 0.;
    marker.response.openingMeters = 16.;
    marker.response.verticalSlipMeters = 4.;
    auto& other = faults.markers.at(9);
    other = marker;
    other.direction = normalizeVector({0., 10. / radiusMeters, 1.});
    if (!collect() || contacts.size() != 2 || !planet::publishTerrain(inventory, faults)) {
        throw std::runtime_error("Cannot reconstruct neighbouring profiles");
    }
    requireSimulationCondition(failures,
                               contacts[0].markerIndex == 3 && contacts[1].markerIndex == 9 &&
                                   contacts[0].cellIndex == contacts[1].cellIndex,
                               "Two markers in one host stay in marker order");
    for (const auto& contact : contacts) {
        const auto& profile = inventory.terrain->rifts.at(contact.markerIndex == 3 ? 0 : 1);
        requireSimulationCondition(
            failures,
            contact.halfLengthMeters == profile.halfLengthMeters &&
                contact.tipLengthMeters == profile.tipLengthMeters &&
                contact.mouthWidthMeters == 2. * profile.halfMouthMeters && contact.mouthWidthMeters > 0. &&
                contact.mouthWidthMeters < open.mouthWidthMeters &&
                contact.outletHeightMeters == terrainColumn(*inventory.terrain, contact.direction).surfaceHeightMeters,
            "Both outlets use the shortened indexed profile and its actual floor");
    }
    other = marker;
    requireSimulationCondition(failures, !collect(), "Coincident profiles fail the shared terrain index");
    other = {};

    // Cross a panel seam by 12.5 cm, leaving the low flank on the old
    // panel. The outlet uses the edge-corrected bed and the new host base.
    const auto previous = locateSurfaceCell(grid, normalizeVector({1., 1. - .25 / radiusMeters, 0.}));
    marker.direction = normalizeVector({1., 1. + .25 / radiusMeters, 0.});
    marker.normal = {-marker.direction.coordinateY, marker.direction.coordinateX, 0.};
    const auto host = locateSurfaceCell(grid, marker.direction);
    inventory.surfaceDisplacementsMeters[previous] = -21.;
    inventory.surfaceDisplacementsMeters[host] = 37.;
    inventory.basalDisplacementsMeters[host] = -12.;
    if (!collect() || contacts.size() != 1 || !planet::publishTerrain(inventory, faults)) {
        throw std::runtime_error("Cannot reconstruct a profile crossing the panel seam");
    }
    const auto& moved = contacts.front();
    const auto floor = terrainColumn(*inventory.terrain, marker.direction);
    requireSimulationCondition(failures,
                               previous != host && moved.cellIndex == host &&
                                   moved.sourceHeightMeters == -12. - radiusMeters / 64. &&
                                   moved.outletHeightMeters == floor.surfaceHeightMeters &&
                                   moved.mouthWidthMeters == .5 && std::abs(moved.outletHeightMeters - (37. - 6.)) > 1.,
                               "A seam crossing keeps one path at the reconstructed floor across a stock jump");

    marker.response.strikeSlipMeters = marker.lengthMeters;
    requireSimulationCondition(failures, collect() && contacts.empty(),
                               "No path after losing the final strike overlap");
    return failures;
}

} // namespace derivean::simulation::test
