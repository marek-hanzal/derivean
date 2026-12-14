#include "voxel-terrain/SubdivisionMatter.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "matter-query/fn/ReadMatter.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "voxel-control/IronMatter.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"

#include <algorithm>
#include <iterator>
#include <limits>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace archive = engine::planetArchive;
namespace control = engine::test::voxelControl;
constexpr double voxelEdgeMeters = engine::voxelGrid::VoxelEdgeMeters;
constexpr world::SpaceBox voxelBounds{{}, {voxelEdgeMeters, voxelEdgeMeters, voxelEdgeMeters}};
constexpr double heatInputJoules = 600000;
// The warm slab exposes the bottom and 65% of each of the four side faces.
constexpr double warmHeightMeters = 0.65 * voxelEdgeMeters;

// Use a separate graph identifier for this local control's geometry.
constexpr archive::GraphSchema controlGraph{0x474E494449564944, 1};

void appendIronBox(control::ControlPoints& points, double lowerCoordinateX, double upperCoordinateX,
                   double lowerCoordinateZ, double upperCoordinateZ, double temperatureKelvin) {
    control::ControlPoints box;
    simulation::test::appendLayer(
        box, lowerCoordinateX, upperCoordinateX - lowerCoordinateX,
        [=](double) {
            return lowerCoordinateZ;
        },
        [=](double) {
            return upperCoordinateZ;
        },
        [](world::MaterialVolume extent) {
            for (auto& corner : extent.cornersMeters) {
                corner.coordinateY *= voxelEdgeMeters;
            }
            return world::MaterialPointInput{extent, {}, 0, {}};
        });
    require(box.size() == subdivisionOwnersPerBox, "iron box must tile into six owners");
    control::assignIron(box, temperatureKelvin);
    points.insert(points.end(), std::make_move_iterator(box.begin()), std::make_move_iterator(box.end()));
}

world::MatterView commitAfter(world::MatterView previous, std::span<const world::MaterialPointInput> inputs) {
    const auto layout = previous->layout;
    if (const auto committed = simulation::commitMatter(previous, inputs, layout); !committed) {
        throw std::runtime_error(committed.error());
    }
    return previous;
}

void checkBalance(const world::VolumeReading& before, const world::VolumeReading& after, double energyAddedJoules) {
    // The volume reduction is exact before the final rounding. Eight binary64 epsilons
    // cover the volume and thermodynamic scaling used to construct each point and the heat input.
    constexpr double tolerance = 8 * std::numeric_limits<double>::epsilon();
    require(before.components.size() == 1 && after.components.size() == 1 &&
                before.components.front().component == control::thermal::ironComponent &&
                after.components.front().component == control::thermal::ironComponent,
            "subdivision control must contain pure iron");
    const auto massKilograms = world::totalMassKilograms(before);
    requireNear(world::totalMassKilograms(after), massKilograms, massKilograms * tolerance, "control iron mass (kg)");
    requireNear(after.occupiedCubicMeters, before.occupiedCubicMeters, before.occupiedCubicMeters * tolerance,
                "control physical volume (m³)");
    const auto expectedEnergyJoules = before.internalEnergyJoules + energyAddedJoules;
    requireNear(after.internalEnergyJoules, expectedEnergyJoules, expectedEnergyJoules * tolerance,
                "control internal energy (J)");
    const auto stationary = [](const auto& matter) {
        return std::ranges::all_of(matter.fields->momentumKilogramMetersPerSecond, [](const auto& momentum) {
            return momentum == world::Vector3Double{};
        });
    };
    require(stationary(before) && stationary(after), "uniform control owners must have zero momentum at every point");
}
} // namespace

SubdivisionMatter makeSubdivisionMatter() {
    control::ControlPoints cool;
    appendIronBox(cool, 0, voxelEdgeMeters, warmHeightMeters, voxelEdgeMeters, 1500);
    control::ControlPoints originalInputs;
    appendIronBox(originalInputs, 0, voxelEdgeMeters, 0, warmHeightMeters, 1900);
    originalInputs.insert(originalInputs.end(), cool.begin(), cool.end());
    const auto original = control::commit(std::move(originalInputs));

    // Cut only the warm slab at its symmetry plane. Keep the cool tetrahedra
    // and their exact properties while moving them to the old warm indices.
    auto dividedInputs = std::move(cool);
    appendIronBox(dividedInputs, 0, voxelEdgeMeters / 2, 0, warmHeightMeters, 1900);
    appendIronBox(dividedInputs, voxelEdgeMeters / 2, voxelEdgeMeters, 0, warmHeightMeters, 1900);
    auto divided = commitAfter(original, dividedInputs);
    const auto warmPoints = std::span(dividedInputs).subspan(subdivisionOwnersPerBox);
    for (auto& point : warmPoints) {
        // Each warm tetrahedron has the same volume and receives the same share of the heat.
        point.internalEnergyJoules += heatInputJoules / static_cast<double>(warmPoints.size());
    }
    auto heated = commitAfter(divided, dividedInputs);

    struct HeatRegion {
        world::SpaceBox bounds;
        double inputJoules;
    };

    constexpr double middleCoordinateX = voxelEdgeMeters / 2;
    constexpr HeatRegion regions[]{
        {{{0, 0, warmHeightMeters}, {voxelEdgeMeters, voxelEdgeMeters, voxelEdgeMeters}}, 0},
        {{{0, 0, 0}, {middleCoordinateX, voxelEdgeMeters, warmHeightMeters}}, heatInputJoules / 2},
        {{{middleCoordinateX, 0, 0}, {voxelEdgeMeters, voxelEdgeMeters, warmHeightMeters}}, heatInputJoules / 2},
        {voxelBounds, heatInputJoules},
    };
    for (const auto& [bounds, inputJoules] : regions) {
        const auto before = checked(world::readAnalyticVolume(original, bounds));
        checkBalance(before, checked(world::readAnalyticVolume(divided, bounds)), 0);
        checkBalance(before, checked(world::readAnalyticVolume(heated, bounds)), inputJoules);
    }
    return {original, std::move(divided), std::move(heated)};
}

RestoredSubdivisionMatter restoreSubdivisionMatter(const world::MatterView& source) {
    const auto time = simulation::time::deepTimeBoundary(0, 16);
    require(time.has_value(), "cannot prepare the subdivision control clock");
    const archive::Archive saved{
        {1, 0, 1, 0}, source->fields, *time, std::vector<std::size_t>(source->fields->extents.size()), {}};
    const auto bytes = checked(archive::encodeArchive(saved, controlGraph));
    auto decoded = checked(archive::decodeArchive(bytes, controlGraph));
    require(decoded.metadata == saved.metadata && decoded.time == saved.time && decoded.matter != saved.matter &&
                decoded.matter->revision == saved.matter->revision &&
                checked(archive::encodeArchive(decoded, controlGraph)) == bytes,
            "v2 restart changed the control clock or encoded inventory");
    auto matter = checked(world::rebuildIndex(std::make_shared<const world::MatterSnapshot>(
                                                  world::MatterSnapshot{std::move(decoded.matter), source->layout, {}}),
                                              source->layout));
    return {std::move(matter), bytes.size()};
}

} // namespace derivean::application::test::voxelTerrain
