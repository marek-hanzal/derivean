#include "ViewChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <array>
#include <string_view>

namespace derivean::engine::test::planetChecks {
namespace {
using namespace planetView;
using simulation::thermodynamics::forsteriteComponent;
using simulation::thermodynamics::ironComponent;
constexpr world::Vector3Double site{0.25, 0.5, 0.125};

// Prescribed endpoint columns test observation only. The two owners have identical component ledgers.
world::MaterialPointInput owner(double leftMeters, double thicknessMeters, double massKilograms,
                                double ironKilograms = 4) {
    world::MaterialVolume extent{{world::Vector3Double{leftMeters, 0, 0},
                                  {leftMeters + 2, 0, 0},
                                  {leftMeters, 3, 0},
                                  {leftMeters, 0, thicknessMeters}}};
    return {extent,
            {{ironComponent, ironKilograms}, {forsteriteComponent, massKilograms - ironKilograms}},
            100,
            {30, 40, 0},
            {{world::MaterialFieldQuantity::momentumX, 0, {40, 0, 0}}}};
}

planetRun::Snapshot observation(std::uint64_t revision, double firstMassKilograms = 10, double ironKilograms = 4,
                                std::size_t accelerationCount = 2) {
    using namespace simulation::thermodynamics;
    const bool start = revision == 1;
    const std::array owners{owner(start ? 0 : 3, start ? 1 : 0.5, firstMassKilograms, ironKilograms),
                            owner(start ? 3 : 0, 1, 10)};
    const auto matter = checked(world::makeMatterView(owners, revision, {{{-1, -1, -1}, {6, 4, 2}}, 1, 1024}));
    const auto time = simulation::time::deepTimeBoundary(revision - 1, Configuration{}.stepCount).value();
    auto sample = std::make_shared<const seededPlanet::Store::Sample>(seededPlanet::Store::Sample{matter, time, {}});
    auto gravity = checked(
        simulation::gravity::assembleGravityField(matter->fields).and_then(simulation::gravity::gravityMechanics));
    planetRun::MaterialColumn::States states;
    for (std::uint32_t point = 0; point < owners.size(); ++point) {
        const auto material = world::pointProperties(*matter->fields, point);
        ThermodynamicState state{EvaluationPurpose::occupiedVolume,
                                 1e9,
                                 start ? 4000. : 4100.,
                                 material.densityKilogramsPerCubicMeter,
                                 material.volumeCubicMeters,
                                 100,
                                 0,
                                 {}};
        for (const auto& component : owners[point].components) {
            state.components.push_back({component.component, component.kilograms, 0,
                                        component.kilograms / material.densityKilogramsPerCubicMeter, 0,
                                        100 / material.massKilograms});
        }
        states.push_back(std::move(state));
    }
    auto report = std::make_shared<simulation::motion::MotionReport>();
    report->acceleration = {{{3, 4, 0}, {-3, 0, 0}}, {{3, 4, 0}, {-3, -4, 0}}};
    report->acceleration.resize(accelerationCount);
    return {1,
            sample,
            std::move(states),
            std::move(gravity),
            {0, 0},
            checked(world::measureSurfaceReference(matter)),
            simulation::initialMixing::algorithmVersion,
            owners.size(),
            std::move(report)};
}

void checkLayers(const Source& source, const Selection& selection) {
    View view{.selection = selection};
    view.section = checked(makeSection(source, view, 0));
    const auto check = [&](Layer layer, std::array<double, 2> expected, std::string_view expectedUnit) {
        view.layer = layer;
        const auto cut = checked(project(source, view, 1));
        require(cut.marker && cut.section && !cut.section->patches.empty(), "motion layer lost the selected cut");
        require(cut.scale.unit == expectedUnit, std::format("motion layer {} expected {}, got {}",
                                                            static_cast<int>(layer), expectedUnit, cut.scale.unit));
        for (std::size_t point = 0; point < expected.size(); ++point) {
            compare(cut.valuesByPoint.at(point), expected[point],
                    std::format("motion layer {} point {} {}", static_cast<int>(layer), point, cut.scale.unit));
        }
    };
    check(Layer::pressureAcceleration, {5, 5}, "m/s²");
    check(Layer::gravityAcceleration, {3, 5}, "m/s²");
    check(Layer::resultantAcceleration, {4, 0}, "m/s²");
    check(Layer::speed, {5, 5}, "m/s");
}
} // namespace

void checkMotionReadings() {
    auto before = observation(1);
    const auto after = observation(2);
    require(after.sample->time.elapsedSeconds == 10, "default Deep Time root must last exactly 10 s");
    const Source start{before};
    Selection fixed{site};
    const auto first = checked(inspect(start, fixed));
    require(first.material && first.material->point == 0 && first.trackedMaterial &&
                first.material->velocityMetersPerSecond == world::Vector3Double{3, 4, 0} &&
                first.velocityMetersPerSecond == world::Vector3Double{2, 4, 0} &&
                first.resultantMetersPerSecondSquared == world::Vector3Double{0, 4, 0},
            "X gradient over 10 kg must give 2 m/s at X=0.25 m, 3 m/s at the centroid and net (0,4,0) m/s²");
    checkLayers(start, fixed);
    const auto vacuum = checked(inspect(start, {{2.5, 0.5, 0.5}}));
    require(!vacuum.material && !vacuum.velocityMetersPerSecond && !vacuum.acceleration &&
                !vacuum.resultantMetersPerSecondSquared && !vacuum.trackedMaterial,
            "vacuum acquired a velocity, an acceleration or a material identity");

    Selection filled{site};
    filled.vacantOrigin = VacantOrigin{after.runIdentity, site};
    require(!checked(inspect(Source{after}, filled)).trackedMaterial, "a filled gap began tracking its new occupant");

    // At this XYZ the thin volume leaves a gap. A new run puts the thicker volume back.
    Selection gap{{3.25, 0.5, 0.5}};
    require(!checked(inspect(Source{after}, gap)).material, "expected a gap above the thin volume");
    gap.vacantOrigin = VacantOrigin{after.runIdentity, gap.positionMeters};
    auto restored = before;
    ++restored.runIdentity;
    const auto occupied = checked(inspect(Source{restored}, gap));
    require(occupied.material && occupied.material->point == 1 && !occupied.trackedMaterial,
            "a vacant selection from the previous run must report the current occupant without tracking it");
    const auto picked = checked(inspect(Source{restored}, {gap.positionMeters}));
    require(picked.trackedMaterial && picked.trackedMaterial->runIdentity == restored.runIdentity &&
                picked.trackedMaterial->point == 1,
            "a fresh selection did not start tracking the restored occupant");

    fixed.materialOrigin = first.trackedMaterial;
    const auto second = checked(inspect(Source{after}, fixed));
    require(second.material && second.material->point == 1 && second.trackedMaterial &&
                second.trackedMaterial->point == 0 &&
                second.trackedMaterial->components == first.trackedMaterial->components,
            "fixed site and retained material followed the same owner after two equal-mass volumes exchanged sites");
    const auto& tracked = *second.trackedMaterial;
    require(world::subtractVectors(tracked.centroidMeters, fixed.materialOrigin->centroidMeters) ==
                world::Vector3Double{3, 0, -0.125},
            "expected centroid displacement (3,0,-0.125) m");
    compare(tracked.volumeCubicMeters - fixed.materialOrigin->volumeCubicMeters, -0.5, "volume change m³");
    compare(tracked.temperatureKelvin - fixed.materialOrigin->temperatureKelvin, 100, "temperature change K");
    const auto changed = observation(2, 9);
    require(!checked(inspect(Source{changed}, fixed)).trackedMaterial, "a child inherited an intact parent comparison");
    const auto exchanged = observation(2, 10, 5);
    require(!checked(inspect(Source{exchanged}, fixed)).trackedMaterial, "equal mass hid changed constituents");
    fixed.materialOrigin->point = 2;
    require(!checked(inspect(Source{after}, fixed)).trackedMaterial, "a missing slot substituted its current occupant");
    fixed.materialOrigin->point = 0;
    ++fixed.materialOrigin->runIdentity;
    require(!checked(inspect(Source{after}, fixed)).trackedMaterial, "new run inherited another run's material");

    auto unrelated = before;
    unrelated.motion = after.motion;
    require(!unrelated.hasBoundMotion() && !inspect(Source{unrelated}, {site}) && !project(Source{unrelated}, {}, 1),
            "a different revision's equal-sized motion column was accepted");

    auto missing = before;
    missing.motion.reset();
    const auto unavailable = checked(inspect(Source{missing}, {site}));
    require(!unavailable.acceleration && !unavailable.resultantMetersPerSecondSquared &&
                unavailable.velocityMetersPerSecond,
            "missing motion report manufactured acceleration or hid the S01 velocity");
    View view{.layer = Layer::pressureAcceleration};
    view.section = checked(makeSection(start, view, 0));
    require(!project(Source{missing}, view, 1), "missing accelerations produced a colored layer");

    // A substituted report fails the source binding before the size check. Bind each malformed column at creation.
    for (const auto count : {0U, 1U, 3U}) {
        const auto malformed = observation(1, 10, 4, count);
        require(malformed.hasBoundMotion() && malformed.motion->acceleration.size() == count,
                "acceleration count control used a foreign or unexpected motion report");
        const auto reading = inspect(Source{malformed}, {site});
        const auto cut = project(Source{malformed}, view, 1);
        require(!reading && !cut && reading.error().contains("one acceleration per committed volume") &&
                    cut.error() == reading.error(),
                std::format("inspection and projection must both reject {} accelerations for two volumes", count));
    }
}
} // namespace derivean::engine::test::planetChecks
