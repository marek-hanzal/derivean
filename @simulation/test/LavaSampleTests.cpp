#include "SimulationTestSupport.hpp"
#include "world-balance/fn/Quantities.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-lava/fn/LavaRelief.hpp"
#include "world-layout/fn/Layout.hpp"
#include "world-layout/fn/SampleMaterial.hpp"
#include "world-terrain-range/fn/TerrainHeightRange.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-terrain/fn/TerrainLimits.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/Volume.hpp"
#include "world-voxel/constant/VoxelSize.hpp"

#include <array>
#include <cmath>
#include <memory>
#include <vector>

namespace derivean::simulation::test {
namespace {
using namespace world;
constexpr double referenceRadiusMeters = 1000.;
constexpr double lobeVolumeCubicMeters = 4096.;
constexpr double densityKilogramsPerCubicMeter = 3000.;
constexpr double specificEnergyJoulesPerKilogram = 4096.;

Vector3Double ray(double acrossMeters, double alongMeters) {
    return normalizeVector({acrossMeters, alongMeters, referenceRadiusMeters});
}

void checkHeightBounds(int& failures, const Terrain& terrain, std::uint32_t cell) {
    const auto limits = terrainColumnLimits(terrain, cell);
    const double peak = lavaThicknessMeters(terrain.lava, cell, ray(0., 0.), referenceRadiusMeters);
    requireSimulationCondition(failures,
                               peak > 0. && limits.min == 0. && limits.max >= peak &&
                                   limits.max == terrain.lava.maximumThicknessMeters[cell],
                               "A lobe alone raises the equivalent upper bound and preserves the lower bound");
    // All corners miss the 32 m lobe. The first hull surrounds its peak.
    const auto rectangle = [](double left, double right) {
        return std::array{ray(left, -35.), ray(right, -35.), ray(left, 35.), ray(right, 35.)};
    };
    std::uint32_t owner{};
    requireSimulationCondition(failures, !terrainHeightRange(terrain, rectangle(-35., 35.), owner) && owner == cell,
                               "A lobe inside an otherwise flat tile requires direct column sampling");
    const auto far = terrainHeightRange(terrain, rectangle(160., 170.), owner);
    requireSimulationCondition(failures,
                               far && owner == cell && far->minimumHeightMeters == 0. && far->maximumHeightMeters == 0.,
                               "A distant part of the same cell retains its flat reference surface");
}

void checkOverlappingLimits(int& failures, const WorldGrid& grid, const LavaRelief& lava, std::uint32_t cell) {
    // At most one rift contributes. Its floor is -8 m and its high lip
    // is 2 + (4 * 6 + 2 * 2) / 7 = 6 m above the common bed.
    const MaterialFrame frame{{0., 0., referenceRadiusMeters}, {Vector3Double{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}}};
    const TerrainRift rift{cell, frame, 20., 1., 3., 6., 2., 7.};
    const auto faulted = buildTerrain(grid, std::vector<double>(grid.totalCellCount, 5.), {rift});
    if (!faulted) {
        requireSimulationCondition(failures, false, "Build the rift under the lava lobe");
        return;
    }
    auto combined = *faulted;
    combined.lava = lava;
    const auto limits = terrainColumnLimits(combined, cell);
    const double bed = equivalentHeightMeters(referenceRadiusMeters, 5.);
    // The constant base has no interpolation correction. The only possible
    // rounding here is the addition of the three equivalent heights.
    requireSimulationNear(failures, "Floor below a lobe", limits.min, bed - 8., 1.e-13, "m");
    requireSimulationNear(failures, "Raised lip below a lobe", limits.max, bed + lava.maximumThicknessMeters[cell] + 6.,
                          1.e-13, "m");
}

void checkLavaContact(int& failures, const MaterialInventory& inventory, std::uint32_t cell, VolumeAddress rock) {
    const auto& terrain = *inventory.terrain;
    const auto radiusAt = [&](Vector3Double direction) {
        const double thickness = lavaThicknessMeters(terrain.lava, cell, direction, referenceRadiusMeters);
        // Invert the sector volume directly, independently of the tangent and radialHeightMeters.
        return std::cbrt(referenceRadiusMeters * referenceRadiusMeters * (referenceRadiusMeters + 3. * thickness));
    };
    const auto up = ray(16., 0.);
    const Vector3Double east{up.coordinateZ, 0., -up.coordinateX};
    const double radius = radiusAt(up);
    const auto column = terrainColumn(terrain, up);
    requireSimulationCondition(failures,
                               !hasTerrainGap(column) && !column.faultMarkerIndex &&
                                   radius > referenceRadiusMeters + voxelEdgeMeters,
                               "The smooth flank rises above the original surface without a fault");
    // One picometre covers the binary64 cube root and subtraction at 1 km.
    requireSimulationNear(failures, "Lobe surface at 16 m", column.surfaceHeightMeters, radius - referenceRadiusMeters,
                          1.e-12, "m");
    requireSimulationCondition(
        failures,
        materialAtPoint(inventory, scaleVector(up, radius - voxelEdgeMeters)).state == MaterialState::Single &&
            materialAtPoint(inventory, scaleVector(up, radius + voxelEdgeMeters)).state == MaterialState::Empty,
        "Points one voxel below and above the lobe have opposite occupancy");

    const MetricCube cube{scaleVector(up, radius), {east, Vector3Double{0., 1., 0.}, up}, voxelEdgeMeters};
    const auto sample = sampleMaterial(inventory, {}, cube);
    if (!sample || sample->shares.size() != 2 || sample->contacts.size() != 1) {
        requireSimulationCondition(failures, false, "One lava surface cuts a voxel above the reference sphere");
        return;
    }
    const auto& contact = sample->contacts.front();
    const bool firstSolid = sample->shares.at(contact.first).region.state == MaterialState::Single;
    const auto& solid = sample->shares.at(firstSolid ? contact.first : contact.second);
    const auto& empty = sample->shares.at(firstSolid ? contact.second : contact.first);
    requireSimulationCondition(
        failures,
        solid.region.state == MaterialState::Single && solid.region.owners == std::vector{PortionAddress{rock, 0}} &&
            empty.region.state == MaterialState::Empty && empty.massKilograms == 0. && empty.internalEnergyJoules == 0.,
        "Only the upper stock contributes mass and energy to the raised voxel");

    // A plane through the centre bisects the voxel. Use the same relative
    // tolerance as the volume partition, also for the uniform stock projection.
    constexpr double face = voxelEdgeMeters * voxelEdgeMeters;
    constexpr double volume = face * voxelEdgeMeters;
    constexpr double mass = volume * densityKilogramsPerCubicMeter;
    constexpr double energy = mass * specificEnergyJoulesPerKilogram;
    requireSimulationNear(failures, "Lava and exterior", solid.volumeCubicMeters + empty.volumeCubicMeters, volume,
                          1.e-9 * volume, "m^3");
    requireSimulationNear(failures, "Lava in bisected voxel", solid.volumeCubicMeters, .5 * volume, 1.e-9 * volume,
                          "m^3");
    requireSimulationNear(failures, "Lava mass", solid.massKilograms, .5 * mass, 1.e-9 * mass, "kg");
    requireSimulationNear(failures, "Lava energy", solid.internalEnergyJoules, .5 * energy, 1.e-9 * energy, "J");

    // Differentiate the radial surface along a physical tangent at its own
    // radius. Millimetre steps on a 32 m lobe give a squared step ratio of
    // 1e-9. Allow 1e-7 for profile derivatives and cube-root cancellation.
    constexpr double stepMeters = .001;
    const auto offset = scaleVector(east, stepMeters / radius);
    const double upper = radiusAt(normalizeVector(addVectors(up, offset)));
    const double lower = radiusAt(normalizeVector(subtractVectors(up, offset)));
    const double slope = (upper - lower) / (2. * stepMeters);
    requireSimulationCondition(failures, slope < 0. && slope > -1., "The falling flank spans the full voxel face");
    const auto expected = scaleVector(subtractVectors(up, scaleVector(east, slope)), face);
    const auto measured = scaleVector(contact.areaVectorSquareMeters, firstSolid ? 1. : -1.);
    requireSimulationNear(failures, "Outward lava contact vector",
                          computeVectorLength(subtractVectors(expected, measured)), 0., 1.e-7 * face, "m^2");
}
} // namespace

int runLavaSampleTests() {
    using namespace world;
    int failures = 0;
    const auto grid = buildWorldGrid(3, std::array{800., 900., referenceRadiusMeters, 1100.}, referenceRadiusMeters);
    const auto sphere = buildTerrain(*grid, {}, {});
    if (!sphere || !sphere->rifts.empty() || !sphere->base.patches.empty()) {
        requireSimulationCondition(failures, false, "Build an undeformed sphere without rifts");
        return failures;
    }
    auto terrain = std::make_shared<Terrain>(*sphere);
    const auto center = ray(0., 0.);
    const auto cell = locateSurfaceCell(*grid, center);
    terrain->lava.lobes.push_back({center, 32., lobeVolumeCubicMeters});
    std::vector<double> volumes(grid->totalCellCount);
    if (!indexLava(terrain->lava, *grid, volumes) ||
        terrain->lava.maximumThicknessMeters.size() != grid->totalCellCount) {
        requireSimulationCondition(failures, false, "Index the isolated lobe and its cell bounds");
        return failures;
    }
    terrain->maximumHeightMeters =
        radialHeightMeters(referenceRadiusMeters, terrain->lava.maximumThicknessMeters[cell]);
    checkHeightBounds(failures, *terrain, cell);
    checkOverlappingLimits(failures, *grid, terrain->lava, cell);

    // All 4096 m³ belong to the central cell. The mean includes that amount
    // once, so the bed after removing the lobe is the reference sphere.
    requireSimulationNear(failures, "Isolated lobe inside one cell", volumes[cell], lobeVolumeCubicMeters,
                          1.e-9 * lobeVolumeCubicMeters, "m^3");
    auto inventory = makeInventory(grid, {{{"rock", 1}, "solid"}}, {{{{"silicate", 1.}}}}, {"start"}).value();
    inventory.terrain = terrain;
    inventory.basalDisplacementsMeters.resize(grid->totalCellCount);
    inventory.surfaceDisplacementsMeters.resize(grid->totalCellCount);
    inventory.surfaceDisplacementsMeters[cell] =
        radialHeightMeters(referenceRadiusMeters, volumes[cell] / grid->cellAreasSquareMeters[cell]);
    const auto rock = columnAddress(*grid, grid->transitionIntervals + 1, cell);
    const auto exterior = columnAddress(*grid, grid->transitionIntervals + 2, cell);
    const double mass = densityKilogramsPerCubicMeter * (volumeCubicMeters(*grid, rock) + lobeVolumeCubicMeters);
    const auto balance = makeBalance(mass, mass * specificEnergyJoulesPerKilogram).value();
    const MaterialContribution stock{{"rock", 1}, {balance, 0, 0, rock}};
    if (!assignMaterial(inventory, rock, std::array{stock}) || !assignMaterial(inventory, exterior, {})) {
        requireSimulationCondition(failures, false, "Assign the upper stock with its lava and empty exterior");
        return failures;
    }
    checkLavaContact(failures, inventory, cell, rock);
    return failures;
}

} // namespace derivean::simulation::test
