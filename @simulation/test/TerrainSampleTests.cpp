// 253 lines keep the shared rift fixture and its section, ownership and subdivision checks together.
#include "SimulationTestSupport.hpp"
#include "TerrainSampleOwnershipChecks.hpp"
#include "TerrainTipTests.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Volume.hpp"

#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::test {
namespace {
using namespace world;
constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr double voxel = .125;
constexpr double density = 3000.;
constexpr double specificEnergy = 4096.;
constexpr MaterialFrame frame{{0., 0., radius}, {Vector3Double{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};

// Invert the sector volume per reference area independently. For |height| <= 10 m
// the leading omitted term 5 height^3 / (3 radius^2) is below 0.05 nm.
double radialOffset(double equivalentMeters) {
    return equivalentMeters * (1. - equivalentMeters / radius);
}

Vector3Double ray(double acrossMeters) {
    const double sine = acrossMeters / radius;
    return {sine, 0., std::sqrt(1. - sine * sine)};
}

MetricCube probe(double acrossMeters, double equivalentMeters) {
    return {scaleVector(ray(acrossMeters), radius + radialOffset(equivalentMeters)), frame.axes, voxel};
}

VolumeAddress rockRoot(const WorldGrid& grid) {
    return columnAddress(grid, grid.transitionIntervals + 3, locateSurfaceCell(grid, frame.axes[2]));
}

MaterialInventory makeRiftInventory() {
    const auto grid = buildWorldGrid(3, planet::referenceRadiiMeters, radius);
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    const auto root = rockRoot(*grid);
    auto exterior = root;
    ++exterior.root[2];
    const double mass = density * volumeCubicMeters(*grid, root);
    const MaterialContribution rock{{"rock", 1}, {makeBalance(mass, mass * specificEnergy).value(), 0, 0, root}};
    if (!assignMaterial(inventory, root, std::array{rock}) || !assignMaterial(inventory, exterior, {})) {
        throw std::runtime_error("Cannot assign the upper rock and its known empty exterior");
    }
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.terrain =
        buildTerrain(*grid, inventory.surfaceDisplacementsMeters, {TerrainRift{17, frame, 500., 1., 4., 8., 1., 12.}});
    if (!inventory.terrain) {
        throw std::runtime_error("Cannot build the single inclined rift");
    }
    return inventory;
}

void checkColumn(int& failures, const MaterialInventory& inventory) {
    // At 2.5 m the wall is halfway between mouth and base. The 42 m² void
    // raises the right lip by 42/12 + 1 m, tapering to 7/8 of that here.
    const auto column = terrainColumn(*inventory.terrain, ray(2.5));
    requireSimulationCondition(failures, hasTerrainGap(column) && column.faultMarkerIndex == 17,
                               "The inclined rift retains its source marker");
    requireSimulationNear(failures, "Floor at 2.5 m", column.floorHeightMeters, radialOffset(-9.), 2.e-9, "m");
    requireSimulationNear(failures, "Ceiling at 2.5 m", column.ceilingHeightMeters, radialOffset(-5.), 2.e-9, "m");
    requireSimulationNear(failures, "Rim at 2.5 m", column.surfaceHeightMeters, radialOffset(3.9375), 2.e-9, "m");
    for (double height : {-9.125, -8.875, -5.125, -4.875, 3.8125, 4.0625}) {
        const auto point = probe(2.5, height).centerMeters;
        const bool solid = height < -9. || (height > -5. && height < 3.9375);
        const auto state = solid ? MaterialState::Single : MaterialState::Empty;
        requireSimulationCondition(failures,
                                   terrainContains(column, radialOffset(height)) == solid &&
                                       materialAtPoint(inventory, point).state == state,
                                   "Point and column agree one voxel either side of all three interfaces");
    }
    requireSimulationCondition(
        failures,
        materialAtPoint(inventory, probe(1. - voxel, .75).centerMeters).state == MaterialState::Empty &&
            materialAtPoint(inventory, probe(1. + voxel, .75).centerMeters).state == MaterialState::Single,
        "Only the outer side of the mouth wall carries rock");
}

struct Section {
    const char* name;
    double rockFraction;
    std::array<bool, 3> emptyPassages;
    double areaInFaces{};
    Vector3Double outwardAreaInFaces{};
};

// Relative stretch is bounded by 3*10/R for conversion of slope, tilt by 4/R.
// Allow two inclined cuts in the same voxel, plus nanometre centre rounding.
constexpr double sectionTolerance = 16.e-6;

MaterialShare measure(int& failures, const MaterialInventory& inventory, const MaterialSample& sample,
                      const MetricCube& cube, const char* name) {
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const PortionAddress rock{rockRoot(*inventory.grid), 0};
    MaterialShare total{};
    double covered = 0.;
    for (const auto& share : sample.shares) {
        covered += share.volumeCubicMeters;
        if (share.region.state == MaterialState::Empty) {
            requireSimulationCondition(
                failures, share.region.owners.empty() && share.massKilograms == 0. && share.internalEnergyJoules == 0.,
                name);
            continue;
        }
        requireSimulationCondition(
            failures, share.region.state == MaterialState::Single && share.region.owners == std::vector{rock}, name);
        total.volumeCubicMeters += share.volumeCubicMeters;
        total.massKilograms += share.massKilograms;
        total.internalEnergyJoules += share.internalEnergyJoules;
    }
    const auto energy = total.volumeCubicMeters > 0. ? std::optional{specificEnergy} : std::nullopt;
    requireSimulationCondition(
        failures, sample.minimumSpecificInternalEnergy == energy && sample.maximumSpecificInternalEnergy == energy,
        name);
    requireSimulationNear(failures, name, covered, volume, 1.e-9 * volume, "m^3");
    // Uniform projection only incurs binary64 rounding, independent of the plane approximation.
    requireSimulationNear(failures, name, total.massKilograms, density * total.volumeCubicMeters,
                          1.e-12 * density * volume, "kg");
    requireSimulationNear(failures, name, total.internalEnergyJoules,
                          specificEnergy * density * total.volumeCubicMeters,
                          1.e-12 * specificEnergy * density * volume, "J");
    return total;
}

MaterialShare checkSection(int& failures, const MaterialInventory& inventory, const MetricCube& cube,
                           const Section& expected, const VolumePartition& partition = {}) {
    const auto sample = sampleMaterial(inventory, partition, cube);
    if (!sample) {
        requireSimulationCondition(failures, false, expected.name);
        return {};
    }
    const auto total = measure(failures, inventory, *sample, cube, expected.name);
    const double face = cube.edgeMeters * cube.edgeMeters;
    const double volume = face * cube.edgeMeters;
    requireSimulationNear(failures, expected.name, total.volumeCubicMeters, volume * expected.rockFraction,
                          volume * sectionTolerance, "m^3");
    const auto regions = expected.areaInFaces > 0. ? 2u : 1u;
    requireSimulationCondition(failures, sample->shares.size() == regions && sample->components.size() == regions,
                               expected.name);
    if (!partition.empty()) {
        requireSimulationCondition(failures, sample->geometry.parts.size() == 2, "Private cut splits the strike axis");
    }
    double area = 0.;
    Vector3Double outward{};
    for (const auto& contact : sample->contacts) {
        area += contact.areaSquareMeters;
        const bool fromRock = sample->shares.at(contact.first).region.state == MaterialState::Single;
        outward = addVectors(outward, scaleVector(contact.areaVectorSquareMeters, fromRock ? 1. : -1.));
    }
    requireSimulationNear(failures, expected.name, area, expected.areaInFaces * face, sectionTolerance * face, "m^2");
    const auto error = subtractVectors(outward, scaleVector(expected.outwardAreaInFaces, face));
    requireSimulationNear(failures, expected.name, computeVectorLength(error), 0., sectionTolerance * face, "m^2");
    for (std::size_t index = 0; index < sample->shares.size(); ++index) {
        if (sample->shares[index].region.state == MaterialState::Empty) {
            for (unsigned axis = 0; axis < 3; ++axis) {
                requireSimulationCondition(
                    failures, hasPassage(*sample, index, 2 * axis, 2 * axis + 1) == expected.emptyPassages[axis],
                    expected.name);
            }
        }
    }
    return total;
}

void checkRotationAndSubdivision(int& failures, const MaterialInventory& inventory) {
    // Rock lies above 8x+3z = -edge in coordinates about the probe centre.
    // Rotating the axes by the 3-4-5 triangle gives 41x-12z >= -5 edge.
    auto parent = probe(2.5, -5. + 2. * voxel / 3.);
    parent.edgeMeters = 2. * voxel;
    parent.axes = {Vector3Double{.8, 0., .6}, frame.axes[1], {-.6, 0., .8}};
    const Section rotated{
        "Rotated ceiling", .5 + 5. / 41., {false, true, true}, 5. * std::sqrt(73.) / 41., {-40. / 41., 0., -15. / 41.}};
    const auto whole = checkSection(failures, inventory, parent, rotated);
    VolumePartition partition;
    requireSimulationCondition(failures,
                               splitVolume(*inventory.grid, partition, rockRoot(*inventory.grid), Division::Horizontal),
                               "Refine the original rock address");
    const auto refined = checkSection(failures, inventory, parent, rotated, partition);
    requireSimulationCondition(failures,
                               refined.massKilograms == whole.massKilograms &&
                                   refined.internalEnergyJoules == whole.internalEnergyJoules &&
                                   refined.volumeCubicMeters == whole.volumeCubicMeters,
                               "Private address splits do not change projected stock");

    MaterialShare sum{};
    for (unsigned child = 0; child < 8; ++child) {
        MetricCube cube{parent.centerMeters, parent.axes, voxel};
        for (unsigned axis = 0; axis < 3; ++axis) {
            const double shift = child & (1u << axis) ? voxel / 2. : -voxel / 2.;
            cube.centerMeters = addVectors(cube.centerMeters, scaleVector(parent.axes[axis], shift));
        }
        const auto sample = sampleMaterial(inventory, {}, cube);
        if (!sample) {
            requireSimulationCondition(failures, false, "Missing rotated child voxel");
            return;
        }
        const auto amount = measure(failures, inventory, *sample, cube, "Rotated child voxel");
        sum.volumeCubicMeters += amount.volumeCubicMeters;
        sum.massKilograms += amount.massKilograms;
        sum.internalEnergyJoules += amount.internalEnergyJoules;
    }
    const double tolerance = sectionTolerance * 8. * voxel * voxel * voxel;
    requireSimulationNear(failures, "Eight voxels", sum.volumeCubicMeters, whole.volumeCubicMeters, tolerance, "m^3");
    requireSimulationNear(failures, "Eight voxels", sum.massKilograms, whole.massKilograms, tolerance * density, "kg");
    requireSimulationNear(failures, "Eight voxels", sum.internalEnergyJoules, whole.internalEnergyJoules,
                          tolerance * density * specificEnergy, "J");
}
} // namespace

int runTerrainSampleTests() {
    int failures = 0;
    auto inventory = makeRiftInventory();
    checkColumn(failures, inventory);
    const auto cavity = probe(2.5, -7.);
    checkSection(failures, inventory, cavity, {"Under the roof", 0., {true, true, true}});
    checkSection(failures, inventory, probe(2.5, 2.), {"Raised rock above the reference sphere", 1., {}});
    checkSection(failures, inventory, probe(2.5, -9. + voxel / 4.),
                 {"Floor", .25, {true, true, false}, 1., {0., 0., 1.}});
    checkSection(failures, inventory, probe(1. + voxel / 4., .75),
                 {"Mouth wall", .75, {false, true, true}, 1., {-1., 0., 0.}});
    // The ceiling drops 8 m in 3 m. The outer flank drops 4.5 m in 12 m.
    const double inclinedArea = std::sqrt(73.) / 8.;
    checkSection(failures, inventory, probe(2.5, -5. + voxel / 3.),
                 {"Ceiling", .625, {false, true, true}, inclinedArea, {-1., 0., -.375}});
    checkSection(failures, inventory, probe(2.5, 3.9375 + voxel / 8.),
                 {"Rim", .375, {true, true, false}, inclinedArea, {.375, 0., 1.}});
    // At the closing tip, integrate the empty width edge/2 - 3z/8 over 0 < z < edge/2.
    checkSection(
        failures, inventory, probe(4., -9.),
        {"Floor meets ceiling", 51. / 64., {false, true, false}, .5 * (1. + inclinedArea), {-.5, 0., 5. / 16.}});
    checkRotationAndSubdivision(failures, inventory);
    checkTerrainSampleOwnership(failures, inventory, rockRoot(*inventory.grid), cavity, probe(2.5, 2.));
    checkTerrainTips(failures, inventory, measure);
    inventory.terrain = buildTerrain(*inventory.grid, inventory.surfaceDisplacementsMeters, {});
    checkSection(failures, inventory, cavity, {"Closing the rift restores the original rock", 1., {}});
    return failures;
}
} // namespace derivean::simulation::test
