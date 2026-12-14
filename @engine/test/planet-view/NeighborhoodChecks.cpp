#include "DirectNeighborhoods.hpp"
#include "ViewChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/ControlVolumes.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/Neighborhoods.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <limits>
#include <type_traits>

namespace derivean::engine::test::planetChecks {
namespace {
using namespace planetView;
using simulation::thermodynamics::forsteriteComponent;
using simulation::thermodynamics::ironComponent;
template <class Material>
constexpr bool acceptsMaterial =
    std::is_constructible_v<Source, world::MatterView, Material, const simulation::gravity::GravityMechanics&,
                            world::SurfaceReference>;
static_assert(acceptsMaterial<const planetRun::MaterialColumn&>);
static_assert(acceptsMaterial<const planetRun::MaterialColumn::States&>);
static_assert(acceptsMaterial<Source::MaterialStates>);
static_assert(!acceptsMaterial<planetRun::MaterialColumn&&>);
static_assert(!acceptsMaterial<const planetRun::MaterialColumn&&>);
static_assert(!acceptsMaterial<planetRun::MaterialColumn::States&&>);

constexpr auto gap = world::Vector3Double{0.5, 0.5, 0.625};
constexpr std::array halfWidths{0.5, 0.125};

simulation::test::ControlPoints controls() {
    simulation::test::ControlPoints points;
    for (const bool hot : {false, true}) {
        simulation::test::appendLayer(
            points, 0, 1,
            [hot](double) {
                return hot ? 0.75 : 0.;
            },
            [hot](double) {
                return hot ? 1. : 0.25;
            },
            [hot](world::MaterialVolume extent) {
                const double volume = world::materialVolumeCubicMeters(extent);
                const double iron = volume * (hot ? 2000 : 4000);
                const double forsterite = hot ? volume * 6000 : 0;
                const double internalEnergy = (iron + forsterite) * (hot ? 700 : 300);
                return world::MaterialPointInput{
                    extent, {{ironComponent, iron}, {forsteriteComponent, forsterite}}, internalEnergy, {}};
            });
    }
    return points;
}

planetRun::MaterialColumn materialFor(const world::MatterView& matter) {
    using namespace simulation::thermodynamics;
    const auto& fields = *matter->fields;
    planetRun::MaterialColumn::States states;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        const auto properties = world::pointProperties(fields, point);
        const bool hot = world::volumeCentroid(fields.extents[point]).coordinateZ > 0.5;
        // Exact prescribed phase endpoints exercise the consumer's weights. S04 solves the production states.
        ThermodynamicState state{EvaluationPurpose::occupiedVolume,
                                 hot ? 30e9 : 10e9,
                                 hot ? 5000. : 3000.,
                                 properties.densityKilogramsPerCubicMeter,
                                 properties.volumeCubicMeters,
                                 fields.internalEnergyJoules[point],
                                 0,
                                 {}};
        for (const auto& component : world::pointComponents(fields, point)) {
            if (component.kilograms > 0) {
                const auto volume = component.kilograms / properties.densityKilogramsPerCubicMeter;
                state.components.push_back({component.component, hot ? 0 : component.kilograms,
                                            hot ? component.kilograms : 0, hot ? 0 : volume, hot ? volume : 0,
                                            hot ? 700. : 300.});
            }
        }
        states.push_back(std::move(state));
    }
    return {matter->fields, std::move(states)};
}

void checkInterface(const Source& source, const planetRun::MaterialColumn& material) {
    const auto reading = checked(inspect(source, {gap}, halfWidths));
    const auto point = checked(inspect(source, {gap}));
    require(reading.positionMeters == gap && !reading.material && !reading.state && !reading.depthMeters &&
                reading.gravityMetersPerSecondSquared > 0 &&
                reading.gravity.accelerationMetersPerSecondSquared ==
                    point.gravity.accelerationMetersPerSecondSquared &&
                reading.gravity.potentialJoulesPerKilogram == point.gravity.potentialJoulesPerKilogram &&
                reading.neighborhoods.size() == halfWidths.size(),
            "a vacuum point must retain its exact XYZ and gravity while reading the requested cubes");
    const auto& wide = reading.neighborhoods[0];
    const auto& empty = reading.neighborhoods[1];
    require(wide.halfWidthMeters == halfWidths[0] && empty.halfWidthMeters == halfWidths[1] &&
                wide.volume.fields == source.matter->fields && empty.volume.fields == source.matter->fields &&
                wide.volume.box.lowerMeters == world::Vector3Double{0, 0, 0.125} &&
                wide.volume.box.upperMeters == world::Vector3Double{1, 1, 1.125},
            "cube order, bounds or source differ from the request");
    require(empty.volume.occupiedCubicMeters == 0 && empty.volume.components.empty() &&
                empty.volume.contributions.empty() && !empty.massWeightedTemperatureKelvin &&
                !empty.occupiedVolumeWeightedPressurePascals && empty.liquidMassKilograms == 0 &&
                empty.liquidComponents.empty() && !empty.liquidMassPercent,
            "a tangent cube must report zero liquid kilograms and absent thermal averages");
    // Intersect 1/8 m³ of 4000 kg/m³ solid and 1/4 m³ of 8000 kg/m³ liquid.
    compare(wide.volume.queryCubicMeters, 1, "cube m³");
    compare(wide.volume.occupiedCubicMeters, 0.375, "occupied m³");
    // 12 tetrahedra, rounded source volumes, clip fractions and weighted sums.
    constexpr double relativeTolerance = 64 * std::numeric_limits<double>::epsilon();
    compareValue(world::totalMassKilograms(wide.volume), 2500, "cube kg", relativeTolerance);
    compareValue(wide.volume.internalEnergyJoules, 1'550'000, "cube J", relativeTolerance);
    compareValue(wide.massWeightedTemperatureKelvin.value(), 4600, "mass-weighted temperature K", relativeTolerance);
    compareValue(wide.occupiedVolumeWeightedPressurePascals.value(), (10e9 + 2 * 30e9) / 3, "occupied mean pressure Pa",
                 relativeTolerance);
    compareValue(wide.liquidMassKilograms.value(), 2000, "liquid kg", relativeTolerance);
    compareValue(wide.liquidMassPercent.value(), 80, "liquid mass %", relativeTolerance);
    require(wide.liquidComponents.size() == 2 && wide.liquidComponents[0].component == ironComponent &&
                wide.liquidComponents[1].component == forsteriteComponent,
            "liquid inventory must retain ascending component keys");
    compareValue(wide.liquidComponents[0].kilograms, 500, "liquid iron kg", relativeTolerance);
    compareValue(wide.liquidComponents[1].kilograms, 1500, "liquid forsterite kg", relativeTolerance);
    compareNeighborhood(wide, directNeighborhood(source.matter, material, gap, halfWidths[0]));
    compareNeighborhood(empty, directNeighborhood(source.matter, material, gap, halfWidths[1]));
}
} // namespace

void checkNeighborhoods() {
    auto layers = controls();
    const auto matter = checked(world::makeMatterView(layers, 1, simulation::test::controlLayout));
    const auto mechanics = checked(
        simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    const auto reference = checked(world::measureSurfaceReference(matter));
    const auto column = materialFor(matter);
    const Source source{matter, column, mechanics, reference};
    checkInterface(source, column);
    for (const double invalid :
         {0., -1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity(),
          std::numeric_limits<double>::denorm_min(), std::numeric_limits<double>::max()}) {
        require(!inspect(source, {gap}, std::array{halfWidths[0], invalid}),
                "an invalid neighborhood must fail the whole physical read");
    }
    auto layout = matter->layout;
    layout.cellWidthMeters /= 2;
    const auto rebuilt = checked(world::rebuildIndex(matter, layout));
    require(rebuilt != matter && rebuilt->fields == matter->fields,
            "S01 index rebuild must retain the physical fields");
    const Source reindexed{rebuilt, column, mechanics, reference};
    const auto original = checked(inspect(source, {gap}, halfWidths));
    const auto repeated = checked(inspect(reindexed, {gap}, halfWidths));
    for (std::size_t neighborhood = 0; neighborhood < halfWidths.size(); ++neighborhood) {
        compareNeighborhood(repeated.neighborhoods[neighborhood], original.neighborhoods[neighborhood], 0);
    }

    std::ranges::reverse(layers);
    const auto reordered =
        checked(world::makeMatterView(layers, matter->fields->revision, simulation::test::controlLayout));
    const auto otherMechanics = checked(
        simulation::gravity::assembleGravityField(reordered->fields).and_then(simulation::gravity::gravityMechanics));
    const auto otherReference = checked(world::measureSurfaceReference(reordered));
    const auto otherColumn = materialFor(reordered);
    const Source wrongColumn{reordered, column, otherMechanics, otherReference};
    const Source wrongGravity{reordered, otherColumn, mechanics, otherReference};
    require(!inspect(wrongColumn, {gap}, halfWidths) && !inspect(wrongGravity, {gap}, halfWidths) &&
                !readNeighborhoods(wrongColumn, gap, halfWidths) && !readNeighborhoods(wrongGravity, gap, halfWidths),
            "equal revision numbers must not permit material or gravity from a differently ordered inventory");
    const Source withoutThermodynamics{matter, Source::MaterialStates{}, mechanics, reference};
    const auto geometric = checked(inspect(withoutThermodynamics, {gap}, halfWidths));
    const auto& occupied = geometric.neighborhoods.front();
    require(occupied.volume.fields == matter->fields &&
                occupied.volume.occupiedCubicMeters == original.neighborhoods.front().volume.occupiedCubicMeters &&
                occupied.volume.occupiedCubicMeters > 0 && !occupied.massWeightedTemperatureKelvin &&
                !occupied.occupiedVolumeWeightedPressurePascals && !occupied.liquidMassKilograms &&
                !occupied.liquidMassPercent && occupied.liquidComponents.empty(),
            "intentionally omitting S04 must preserve occupied geometry and leave thermal readings unavailable");
    checkInterface({reordered, otherColumn, otherMechanics, otherReference}, otherColumn);
}
} // namespace derivean::engine::test::planetChecks
