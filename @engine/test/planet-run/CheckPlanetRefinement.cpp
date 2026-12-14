#include "CheckPlanetRefinement.hpp"
#include "RunExpectations.hpp"
#include "gravity/fn/Gravity.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/schema/PlanetBindings.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "refinement-execution/fn/BeginRefinementSample.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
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

using Partitions = std::map<std::uint32_t, std::vector<std::uint32_t>>;

Partitions dividedOwners(const world::MaterialFields& coarse, const world::MaterialFields& refined) {
    Partitions result;
    for (std::uint32_t owner = 0; owner < refined.extents.size(); ++owner) {
        const auto& extent = refined.extents[owner];
        if (owner < coarse.extents.size() && extent.cornersMeters == coarse.extents[owner].cornersMeters) {
            continue;
        }
        const auto center = world::volumeCentroid(extent);
        const auto parent = std::ranges::find_if(coarse.extents, [&](const world::MaterialVolume& source) {
            return world::containsPosition(source, center);
        });
        require(parent != coarse.extents.end(), "refined centroid left its original support");
        result[static_cast<std::uint32_t>(parent - coarse.extents.begin())].push_back(owner);
    }
    return result;
}

double ironFraction(const world::MaterialFields& fields, std::uint32_t owner) {
    double iron = 0;
    double mass = 0;
    for (const auto& component : world::pointComponents(fields, owner)) {
        mass += component.kilograms;
        if (component.component == simulation::thermodynamics::ironComponent) {
            iron = component.kilograms;
        }
    }
    return iron / mass;
}

bool shareFace(const world::MaterialVolume& first, const world::MaterialVolume& second) {
    const auto common = std::ranges::count_if(first.cornersMeters, [&](world::Vector3Double corner) {
        return std::ranges::find(second.cornersMeters, corner) != second.cornersMeters.end();
    });
    return common == 3;
}

void checkSelection(const planetRun::Snapshot& coarse, const Partitions& partitions) {
    const auto& fields = *coarse.sample->matter->fields;
    const auto first = partitions.begin()->first;
    const auto second = partitions.rbegin()->first;
    require(coarse.layerByPoint[first] == coarse.layerByPoint[second] &&
                shareFace(fields.extents[first], fields.extents[second]),
            "the selected volumes do not enclose one composition interface in a shell");
    double largest = 0;
    for (std::uint32_t owner = 0; owner < fields.extents.size(); ++owner) {
        for (std::uint32_t neighbor = 0; neighbor < owner; ++neighbor) {
            if (coarse.layerByPoint[owner] == coarse.layerByPoint[neighbor] &&
                shareFace(fields.extents[owner], fields.extents[neighbor])) {
                largest = std::max(largest, std::abs(ironFraction(fields, owner) - ironFraction(fields, neighbor)));
            }
        }
    }
    const double jump = std::abs(ironFraction(fields, first) - ironFraction(fields, second));
    require(jump > 64 * std::numeric_limits<double>::epsilon(), "selected composition traces coincide");
    compare(jump, largest, "iron mass fraction contrast", 8 * std::numeric_limits<double>::epsilon());
    std::printf("S09f | interface owners %u and %u, Fe mass fraction jump %.17g\n", first, second, jump);
}

void checkConservativeChildren(const planetRun::Snapshot& coarse, const planetRun::Snapshot& refined,
                               std::uint32_t parent, const std::vector<std::uint32_t>& children) {
    const auto& source = *coarse.sample->matter->fields;
    const auto& output = *refined.sample->matter->fields;
    const auto totals = world::pointProperties(source, parent);
    std::map<std::uint32_t, double> kilograms;
    double totalVolume = 0;
    double totalJoules = 0;
    double largestVolume = 0;
    for (const auto child : children) {
        require(refined.layerByPoint[child] == coarse.layerByPoint[parent], "a child changed its S08 shell");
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
    require(largestVolume <= 0.75 * totals.volumeCubicMeters, "largest child support exceeds the precision allowance");
    std::printf("S09f | owner %u, occupied %.17g m³ conserved, largest child %.17g m³\n", parent,
                totals.volumeCubicMeters, largestVolume);
}

void checkMeanGravity(const planetRun::Snapshot& coarse, const planetRun::Snapshot& refined, std::uint32_t parent,
                      const std::vector<std::uint32_t>& children) {
    const auto& source = coarse.mechanics;
    const auto& output = refined.mechanics;
    double coarseError = 0;
    double refinedError = 0;
    const auto& fields = *refined.sample->matter->fields;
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

void checkRequestBounds(const planetRun::Snapshot& coarse, const Partitions& partitions) {
    const auto& matter = coarse.sample->matter;
    const auto pointCount = matter->fields->extents.size();
    const auto interval = simulation::time::prepareDeepTimeSample(coarse.sample->time).value();
    const auto root = simulation::interval::rootInterval(matter->fields->revision);
    const simulation::graph::CalculationContext context{1, root, interval.physical, 0};

    const auto roomyLimit = pointCount + 2 * planetRun::maximumAddedCompositionPoints;
    const auto shortLayers = std::span(coarse.layerByPoint).first(pointCount - 1);
    const auto badLayers = planetRun::compositionRefinement(matter, shortLayers, roomyLimit)(matter, context);
    require(!badLayers && badLayers.error().contains("layer mapping"), "refinement accepted a short source layer map");
    const auto requests = planetRun::compositionRefinement(matter, coarse.layerByPoint, roomyLimit);
    require(checked(requests(matter, context)).size() == planetRun::compositionInterfaceOwners,
            "original view did not produce both composition requests");
    const std::array owners{partitions.begin()->first, partitions.rbegin()->first};
    const auto repaired = checked(world::refineMatter(matter, owners));
    require(repaired.matter->fields->revision == matter->fields->revision &&
                repaired.matter->fields->extents.size() > pointCount,
            "a private repair must change owner count within the source revision");
    require(checked(requests(repaired.matter, context)).empty(), "a changed view read the source layer ordering again");

    WorkQueue queue{1};
    auto changed = coarse;
    for (const auto invalidInitialCount : {pointCount + 2, pointCount - planetRun::maximumAddedCompositionPoints - 1,
                                           std::numeric_limits<std::size_t>::max()}) {
        changed.initialPointCount = invalidInitialCount;
        const auto result = planetRun::PlanetModel::advance(changed, interval, queue);
        require(!result && result.error().contains("point count"), "invalid initial count admitted a physical step");
    }
}

void checkDerivedRejection(const planetRun::Snapshot& coarse) {
    WorkQueue queue{1};
    const auto prepared = simulation::time::prepareDeepTimeSample(coarse.sample->time).value();
    const auto root = simulation::interval::rootInterval(coarse.sample->matter->fields->revision);
    const auto pointLimit = coarse.initialPointCount + planetRun::maximumAddedCompositionPoints;
    refinement::RefinementLimits limits;
    limits.matter.maximumResultPoints = pointLimit;
    limits.maximumSpatialRepairs = 1;
    limits.budget.work = pointLimit * 100;
    for (const bool rejectMaterial : {true, false}) {
        seededPlanet::Store store{*coarse.sample};
        const auto unrefined = store.read();
        auto inputs = planetRun::planetDerivation(coarse, pointLimit, {});
        const std::string failure = rejectMaterial ? "refined S04 test rejection" : "refined S05 test rejection";
        if (rejectMaterial) {
            inputs.recoverMaterial = [&](const world::MatterView& candidate)
                -> std::expected<decltype(planetRun::PlanetMaterial::value), std::string> {
                require(candidate != unrefined->matter, "S04 ran before spatial refinement");
                return std::unexpected(failure);
            };
        } else {
            inputs.integrateGravity = [&](const world::MatterView& candidate)
                -> std::expected<decltype(planetRun::PlanetGravity::value), std::string> {
                require(candidate != unrefined->matter, "S05 ran before spatial refinement");
                return std::unexpected(failure);
            };
        }
        auto attempt = refinement::beginRefinementSample<planetRun::PlanetGraph, planetRun::PlanetBindings>(
            store, unrefined, prepared, root, std::move(inputs), limits);
        const auto result = execution::executeSample(attempt, queue);
        require(!result && result.error().reason == failure &&
                    attempt.counts.refinedParents == planetRun::compositionInterfaceOwners && !attempt.published &&
                    store.read() == unrefined,
                std::format("{} failed to reject the whole candidate", failure));
    }
}
} // namespace

void checkPlanetRefinement(const planetRun::Snapshot& coarse, const planetRun::Snapshot& refined) {
    const auto& source = *coarse.sample->matter->fields;
    const auto& output = *refined.sample->matter->fields;
    require(refined.initialPointCount == coarse.initialPointCount && coarse.initialPointCount == source.extents.size(),
            "partition changed the initial point count");
    const auto partitions = dividedOwners(source, output);
    require(partitions.size() == 2, "did not divide two volumes on the selected interface");
    checkSelection(coarse, partitions);
    checkRequestBounds(coarse, partitions);
    checkDerivedRejection(coarse);
    for (const auto& [parent, children] : partitions) {
        checkConservativeChildren(coarse, refined, parent, children);
        checkMeanGravity(coarse, refined, parent, children);
    }
}
} // namespace derivean::engine::test::planetChecks
