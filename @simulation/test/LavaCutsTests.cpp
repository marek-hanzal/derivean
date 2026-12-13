#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-material/fn/Inventory.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/constant/VoxelSize.hpp"

#include <array>
#include <cmath>
#include <memory>

namespace derivean::simulation::test {
namespace {

using namespace world;
constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr MaterialFrame frame{{0., 0., radius}, {Vector3Double{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};

Vector3Double direction(double across, double along) {
    const double sine = across / radius;
    const double cosine = std::sqrt(1. - sine * sine);
    return {sine, cosine * std::sin(along / radius), cosine * std::cos(along / radius)};
}

MetricCube probe(double across, double along, double rise, double edge = voxelEdgeMeters) {
    return {scaleVector(direction(across, along), radius + radialHeightMeters(radius, rise)), frame.axes, edge};
}

void checkCut(int& failures, const MaterialInventory& inventory, const char* name, MetricCube cube,
              double emptyFraction, std::array<bool, 3> passages) {
    const auto sample = sampleMaterial(inventory, {}, cube);
    if (!sample) {
        requireSimulationCondition(failures, false, name);
        return;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    double covered{}, empty{};
    std::array<bool, 3> connected{};
    for (std::size_t index = 0; index < sample->shares.size(); ++index) {
        const auto& share = sample->shares[index];
        covered += share.volumeCubicMeters;
        if (share.region.state == MaterialState::Empty) {
            empty += share.volumeCubicMeters;
            for (unsigned axis = 0; axis < 3; ++axis) {
                connected[axis] |= hasPassage(*sample, index, 2 * axis, 2 * axis + 1);
            }
        }
    }
    // Flat-frame sections allow 10/R in tilt and 3*5/R in radial stretch,
    // plus nanometre rounding of the absolute probe centre.
    requireSimulationNear(failures, name, covered, volume, 1.e-9 * volume, "m³");
    requireSimulationNear(failures, name, empty, emptyFraction * volume, 5.e-6 * volume, "m³");
    requireSimulationCondition(failures, connected == passages, name);
}

// This cube contains both tips and both flanks. The bare rift balances.
// Only the central 16 m adds rock, with no contribution from the drained gap.
void checkVolume(int& failures, const MaterialInventory& inventory, const char* name, double addedAreaSquareMeters) {
    constexpr double edge = 32.;
    const double fraction = 16. * addedAreaSquareMeters / (edge * edge * edge);
    checkCut(failures, inventory, name, probe(0., 0., 0., edge), .5 - fraction, {true, true, false});
}

void checkRoof(int& failures, const MaterialInventory& inventory, TerrainRift& rift) {
    // The slot opens at -5 m. After filling both undercuts a 0.5 m roof
    // separates the drained channel from the exterior at the reference sphere.
    const auto unsupported = riftSection(rift, 0., {3., .5, .5});
    requireSimulationCondition(failures, !hasTerrainGap(unsupported) && unsupported.surfaceHeightMeters == -2.,
                               "At 3 m fill the side pockets still interrupt roof support");
    rift.lava = {4., .5, .5};
    const auto column = terrainColumn(*inventory.terrain, frame.axes[2]);
    requireSimulationCondition(failures,
                               column.faultMarkerIndex == 17 && column.surfaceHeightMeters == 0. &&
                                   column.floorHeightMeters == radialHeightMeters(radius, -1.) &&
                                   column.ceilingHeightMeters == radialHeightMeters(radius, -.5) &&
                                   !terrainContains(column, column.floorHeightMeters) &&
                                   terrainContains(column, column.ceilingHeightMeters) &&
                                   !terrainContains(column, column.surfaceHeightMeters),
                               "Outward ownership at all three channel boundaries");
    requireSimulationCondition(failures, riftSection(rift, 0.).surfaceHeightMeters == -5.,
                               "The original displacement calculation still sees the bare slot");
    checkCut(failures, inventory, "Drain across four cells", probe(0., 0., -.75), 1., {true, true, true});
    checkCut(failures, inventory, "Raised floor", probe(0., 0., -1.), .5, {true, true, false});
    checkCut(failures, inventory, "Roof between two separate voids", probe(0., 0., 0., 1.5), 2. / 3.,
             {true, true, false});
    // Two 2 m by 4 m triangular pockets, plus the 2 m mouth with a 4 m
    // fill and 0.5 m roof. Without drainage the extra half metre stays.
    checkVolume(failures, inventory, "Drained channel including both flanks and tips", 8. + 2. * 4.5);
    rift.lava = {4.5, 0., .5};
    requireSimulationCondition(failures, !hasTerrainGap(terrainColumn(*inventory.terrain, frame.axes[2])),
                               "Freezing without drainage closes the section");
    checkCut(failures, inventory, "Solid former drain", probe(0., 0., -.75), 0., {});
    checkVolume(failures, inventory, "Sealed channel including both flanks and tips", 8. + 2. * 5.);
    rift.lava = {6., 0., 0.};
    const auto full = terrainColumn(*inventory.terrain, frame.axes[2]);
    requireSimulationCondition(failures, full.surfaceHeightMeters == radialHeightMeters(radius, 1.),
                               "At capacity the channel meets the lower positive-transverse lip");
}

void checkSides(int& failures, const MaterialInventory& inventory, TerrainRift& rift) {
    rift.lava = {2., 0., 0.};
    // Each pocket still contains an empty triangle of base 1 m and height 2 m.
    checkVolume(failures, inventory, "Partly filled pockets including both flanks and tips", 2. * (4. - 1.) + 2. * 2.);
    const auto column = [&](double across, double along) {
        return terrainColumn(*inventory.terrain, direction(across, along));
    };
    for (double sign : {-1., 1.}) {
        const auto lip = riftSection(rift, sign, rift.lava);
        requireSimulationCondition(failures,
                                   lip.surfaceHeightMeters == 2. - sign && lip.floorHeightMeters == -3. &&
                                       lip.ceilingHeightMeters == -1.,
                                   "The exact mouth boundary belongs to its signed flank");
        const auto side = column(sign * 1.5, 0.);
        const double flank = (2. - sign) * (1. - .5 / 9.);
        requireSimulationCondition(failures,
                                   side.floorHeightMeters == radialHeightMeters(radius, -3.) &&
                                       side.ceilingHeightMeters == radialHeightMeters(radius, -2.) &&
                                       side.surfaceHeightMeters == radialHeightMeters(radius, flank) &&
                                       !hasTerrainGap(column(sign * 2.5, 0.)),
                                   "A rising floor stops at the original inclined ceiling");
        // At |x| = 2, the underside descends twice as fast as the outward distance.
        // The empty width at height z above the fill is edge/2 - z/2 for 0 < z < edge/2.
        checkCut(failures, inventory, "Closing undercut", probe(sign * 2., 0., -3.), 3. / 16., {false, true, false});
        checkCut(failures, inventory, "Filled side pocket", probe(sign * 2.5, 0., -4.5), 0., {});
        checkCut(failures, inventory, "Fill ends at the tip join", probe(0., sign * 8., -4.), .5, {true, false, true});
        checkCut(failures, inventory, "Unfilled tip", probe(0., sign * 10., -2.25), 1., {true, true, true});
        requireSimulationNear(failures, "Original half-scale tip floor", column(0., sign * 10.).surfaceHeightMeters,
                              radialHeightMeters(radius, -2.5), 1.e-12, "m");
    }
}

} // namespace

int runLavaCutsTests() {
    int failures{};
    const auto grid = buildWorldGrid(2, planet::referenceRadiiMeters, radius);
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    for (double across : {-1., 1.}) {
        for (double along : {-1., 1.}) {
            const auto cell = locateSurfaceCell(*grid, direction(across, along));
            const auto rock = columnAddress(*grid, grid->transitionIntervals + 3, cell);
            auto exterior = rock;
            ++exterior.root[2];
            const MaterialContribution portion{{"rock", 1}, {makeBalance(1., 2.).value(), 0, 0, rock}};
            if (!assignMaterial(inventory, rock, std::array{portion}) || !assignMaterial(inventory, exterior, {})) {
                requireSimulationCondition(failures, false, "Assign four stocks around the fracture axis");
                return failures;
            }
        }
    }
    const TerrainRift rift{17, frame, 12., 1., 3., 4., -1., 9., 4.};
    const auto base = buildTerrain(*grid, {}, {rift});
    if (!base) {
        requireSimulationCondition(failures, false, "Index the fracture across a four-cell corner");
        return failures;
    }
    auto terrain = std::make_shared<Terrain>(*base);
    inventory.terrain = terrain;
    checkRoof(failures, inventory, terrain->rifts.front());
    checkSides(failures, inventory, terrain->rifts.front());
    terrain->rifts.front().tipLengthMeters = rift.halfLengthMeters;
    const auto join = terrainColumn(*inventory.terrain, frame.axes[2]);
    requireSimulationCondition(failures, join.surfaceHeightMeters == radialHeightMeters(radius, -5.),
                               "Where two tips meet the full-scale section still belongs to the tips");
    checkCut(failures, inventory, "No central reach", probe(0., 0., -4.), 1., {true, true, true});
    return failures;
}

} // namespace derivean::simulation::test
