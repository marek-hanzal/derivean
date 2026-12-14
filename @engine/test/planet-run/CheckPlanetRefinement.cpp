#include "CheckPlanetRefinement.hpp"
#include "RunExpectations.hpp"
#include "calculation-execution/schema/ExecutionAttempt.hpp"
#include "gravity/fn/Gravity.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/fn/RefinedPlanetLayers.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include <algorithm>
#include <array>
#include <limits>
#include <map>

namespace derivean::engine::test::planetChecks {
namespace {
namespace gravity = simulation::gravity;
using PlanetClock = simulation::time::SampleTime;
template <class Graph, class Bindings>
constexpr bool projectsSpatialFields =
    execution::ExecutionAttempt<Graph, PlanetClock, std::monostate, Bindings>::preservesSpatialFields;
using RefinementGraph = simulation::refinement::RefinementGraph;

static_assert(projectsSpatialFields<RefinementGraph, refinement::RefinementBindings>);
static_assert(projectsSpatialFields<planetRun::PlanetGraph, planetRun::PlanetBindings>);
static_assert(!projectsSpatialFields<RefinementGraph, planetRun::PlanetBindings>);
static_assert(!projectsSpatialFields<planetRun::PlanetGraph, refinement::RefinementBindings>);

void checkConservativeChildren(const planetRun::Snapshot& coarse, const world::MaterialFields& output,
                               std::span<const std::size_t> layers, std::uint32_t parent,
                               const world::MatterChildPoints& children) {
    const auto& source = *coarse.sample->matter->fields;
    const auto totals = world::pointProperties(source, parent);
    std::map<std::uint32_t, double> kilograms;
    double totalVolume = 0;
    double totalJoules = 0;
    double largestVolume = 0;
    for (const auto child : children) {
        require(layers[child] == coarse.layerByPoint[parent], "a child changed its S08 shell");
        const auto properties = world::pointProperties(output, child);
        largestVolume = std::max(largestVolume, properties.volumeCubicMeters);
        totalVolume += properties.volumeCubicMeters;
        totalJoules += output.internalEnergyJoules[child];
        for (const auto& component : world::pointComponents(output, child)) {
            kilograms[component.component] += component.kilograms;
        }
        compare(properties.densityKilogramsPerCubicMeter, totals.densityKilogramsPerCubicMeter, "child density kg/m³",
                totals.densityKilogramsPerCubicMeter * 1e-10);
        require(output.momentumKilogramMetersPerSecond[child] == world::Vector3Double{},
                "remap imparted momentum to a resting child");
    }
    // The exact S09e remap allows 10⁻¹⁰ in each child trace; the integral budget has the same relative bound.
    compare(totalVolume, totals.volumeCubicMeters, "parent occupied m³", totals.volumeCubicMeters * 1e-10);
    compare(totalJoules, source.internalEnergyJoules[parent], "source internal J",
            std::abs(source.internalEnergyJoules[parent]) * 1e-10);
    for (const auto& component : world::pointComponents(source, parent)) {
        compare(kilograms.at(component.component), component.kilograms, "source constituent kg",
                component.kilograms * 1e-10);
    }
    require(largestVolume < totals.volumeCubicMeters, "a child did not reduce its parent support");
    std::printf("S09f | owner %u, occupied %.17g m³ conserved, largest child %.17g m³\n", parent,
                totals.volumeCubicMeters, largestVolume);
}

void checkMeanGravity(const gravity::GravityMechanics& source, const gravity::GravityMechanics& output,
                      std::uint32_t parent, const world::MatterChildPoints& children) {
    double coarseError = 0;
    double refinedError = 0;
    const auto& fields = *output.field->fields;
    for (const auto child : children) {
        const auto center = world::volumeCentroid(fields.extents[child]);
        // The analytic point field on the undivided body supplies a common reference on the same sample sites.
        const auto original = checked(gravity::gravityAt(source.field, center));
        const auto preserved = checked(gravity::gravityAt(output.field, center));
        const auto acceleration = original.accelerationMetersPerSecondSquared;
        compare(world::computeVectorLength(
                    world::subtractVectors(preserved.accelerationMetersPerSecondSquared, acceleration)),
                0, "change in physical point field m/s²", 1e-8);
        const double mass = output.field->massesKilograms[child];
        const auto coarseResidual =
            world::subtractVectors(source.volumes[parent].meanAccelerationMetersPerSecondSquared, acceleration);
        const auto refinedResidual =
            world::subtractVectors(output.volumes[child].meanAccelerationMetersPerSecondSquared, acceleration);
        coarseError += mass * world::computeVectorLengthSquared(coarseResidual);
        refinedError += mass * world::computeVectorLengthSquared(refinedResidual);
    }
    const double mass = source.field->massesKilograms[parent];
    const double coarseRootMeanSquare = std::sqrt(coarseError / mass);
    const double refinedRootMeanSquare = std::sqrt(refinedError / mass);
    require(refinedRootMeanSquare < coarseRootMeanSquare,
            std::format("owner {} gravity mean RMS {:.17g} -> {:.17g} m/s²", parent, coarseRootMeanSquare,
                        refinedRootMeanSquare));
    std::printf("S09f | owner %u, sampled gravity-mean RMS %.17g -> %.17g m/s²\n", parent, coarseRootMeanSquare,
                refinedRootMeanSquare);
}

// Isolate the S09e remap at zero elapsed time. Comparing moved children to the original
// supports would mix pressure work and gravitational work into a remeshing check.
void checkPartition(const planetRun::Snapshot& coarse) {
    const auto count = coarse.material.size();
    const auto& source = coarse.sample->matter;
    const std::array owners{std::uint32_t{0}, static_cast<std::uint32_t>(count - 1)};
    const auto partition = checked(world::refineMatter(source, owners));
    const auto& fields = partition.matter->fields;
    require(partition.changes.size() == owners.size() && fields->revision == source->fields->revision &&
                fields->extents.size() > count,
            "private remap lost an owner or advanced the revision");
    auto layers = coarse.layerByPoint;
    accept(planetRun::extendPlanetLayers(layers, partition.changes, fields->extents.size()));
    const auto original = checked(gravity::gravityMechanics(coarse.mechanics.field));
    const auto projected = checked(gravity::gravityMechanics(checked(gravity::assembleGravityField(fields))));
    for (const auto& change : partition.changes) {
        checkConservativeChildren(coarse, *fields, layers, change.ancestorPoint, change.childPoints);
        checkMeanGravity(original, projected, change.ancestorPoint, change.childPoints);
    }
    const auto& first = partition.changes.front();
    auto invalid = first;
    invalid.ancestorPoint = static_cast<std::uint32_t>(layers.size());
    require(!planetRun::extendPlanetLayers(layers, std::array{invalid}, layers.size()),
            "layer extension accepted a nonexistent parent");
}
} // namespace

void checkPlanetRefinement(const planetRun::Snapshot& coarse, const planetRun::Snapshot& refined) {
    const auto& source = coarse.sample->matter;
    const auto count = coarse.initialPointCount;
    const auto limits = planetRun::planetRefinementLimits(count);
    require(count == source->fields->extents.size() && refined.initialPointCount == count &&
                refined.material.size() >= count && refined.material.size() <= limits.matter.maximumResultPoints &&
                refined.lastInterval && refined.lastInterval->materialVolumesBefore == count &&
                refined.lastInterval->materialVolumesAfter == refined.material.size(),
            "spatial repair changed the initial count or escaped the production point limit");
    const auto interval = simulation::time::prepareDeepTimeSample(coarse.sample->time).value();
    const auto root = simulation::interval::rootInterval(source->fields->revision);
    const simulation::graph::CalculationContext context{1, root, interval.physical, 0};
    const auto inputs =
        planetRun::planetRefinementInputs(planetRun::planetDerivation(coarse), limits.matter.maximumResultPoints);
    const std::array<world::MatterView, 2> invalidViews{nullptr, std::make_shared<const world::MatterSnapshot>()};
    for (const auto& invalid : invalidViews) {
        require(!inputs.requests(invalid, context), "motion accuracy accepted an empty candidate");
    }
    WorkQueue queue{1};
    for (auto invalidCount : {std::size_t{0}, count + 1, std::numeric_limits<std::size_t>::max()}) {
        auto changed = coarse;
        changed.initialPointCount = invalidCount;
        const auto result = planetRun::PlanetModel::advance(changed, interval, queue);
        require(!result && result.error().contains("point count"), "invalid initial count admitted a step");
    }
    checkPartition(coarse);
}
} // namespace derivean::engine::test::planetChecks
