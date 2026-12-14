#include "CheckRestoredPlanet.hpp"
#include "ProductionControl.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::engine::test {
namespace {
using planetChecks::checked;
constexpr std::uint64_t stepCount = 14'415'511'680'000'000;

void rejects(const planetArchive::Archive& archive, std::string_view expected) {
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto restored = planetRestoration::decode(bytes, 2);
    require(!restored && restored.error().contains(expected),
            std::format("expected '{}', got '{}'", expected,
                        restored ? "successful publication candidate" : restored.error()));
}

void checkInitialMotion() {
    auto geometry = productionControlGeometry();
    auto& points = geometry.points;
    const auto clock = simulation::time::deepTimeBoundary(0, stepCount).value();
    planetArchive::Archive archive{
        {1, 42, 1, 0, 0}, checked(world::assembleMaterialFields(points, 1)), clock, geometry.layerByPoint, {}};
    const auto quiet = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    points[0].momentumKilogramMetersPerSecond = {1e20, 0, 0};
    points[1].momentumKilogramMetersPerSecond = {-1e20, 0, 0};
    archive.matter = checked(world::assembleMaterialFields(points, 1));
    rejects(archive, "Production planet point 0 must be at rest");
    const auto captured = planetRestoration::encode(captureWithFields(quiet, archive.matter));
    require(!captured && captured.error().contains("Production planet point 0 must be at rest"),
            "step-zero capture accepted opposing local impulses");
    points[0].momentumKilogramMetersPerSecond = points[1].momentumKilogramMetersPerSecond = {};
    points[0].fieldGradients.push_back({world::MaterialFieldQuantity::momentumX, 0, {0.01, 0, 0}});
    archive.matter = checked(world::assembleMaterialFields(points, 1));
    rejects(archive, "cannot continue from spatial material gradients");
    points[0].fieldGradients.clear();
    constexpr double stretch = 1 + 0x1p-14;
    constexpr world::Vector3Double shift{128, -64, 32};
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            if (corner != world::Vector3Double{}) {
                corner.coordinateX *= stretch;
                corner = addVectors(corner, shift);
            }
        }
    }
    archive.matter = checked(world::assembleMaterialFields(points, 1));
    const auto displaced = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    const auto& reference = displaced.snapshot->reference;
    // The central 1/64 of the mass moves by 3/4 of the shift. Moving its fixed apex inside
    // the closed shell leaves occupied volume unchanged. The stretch multiplies it by its factor.
    const auto expectedCenter = scaleVector(shift, 1 - 1.0 / 256);
    const auto expectedRadius = quiet.snapshot->reference.radiusMeters * std::cbrt(stretch);
    const auto toleranceMeters = 64 * std::numeric_limits<double>::epsilon() * expectedRadius;
    const auto offset = computeVectorLength(subtractVectors(reference.centerOfMassMeters, expectedCenter));
    require(offset <= toleranceMeters && std::abs(reference.radiusMeters - expectedRadius) <= toleranceMeters,
            std::format("center error {:.17g} m, radius {:.17g} m, expected {:.17g} m within {:.17g} m", offset,
                        reference.radiusMeters, expectedRadius, toleranceMeters));
    archive.metadata.originRunIdentity = displaced.runIdentity;
    require(checked(planetRestoration::encode(displaced)) == checked(planetArchive::encodeArchive(archive)),
            "restoration changed the connected S07 geometry");
    points[20].extent.cornersMeters[1].coordinateX += 0.125;
    archive.matter = checked(world::assembleMaterialFields(points, 1));
    rejects(archive, "Inconsistent S07 shared vertex");
}

// Independent bisection control. A later motion can carry the common vertex off its original line.
world::Vector3Double splitEdge(simulation::hydrostatic::HydrostaticGeometry& geometry, world::Vector3Double first,
                               world::Vector3Double second, std::size_t ownerCount) {
    const auto originalCount = geometry.points.size();
    auto middle = world::scaleVector(world::addVectors(first, second), 0.5);
    middle.coordinateX += 0.125;
    for (std::size_t owner = 0; owner < originalCount; ++owner) {
        auto& retained = geometry.points[owner];
        auto& corners = retained.extent.cornersMeters;
        const auto lower = std::ranges::find(corners, first);
        const auto upper = std::ranges::find(corners, second);
        if (lower == corners.end() || upper == corners.end()) {
            continue;
        }
        require(lower < upper, "unexpected S06 edge ordering");
        for (auto& component : retained.components) {
            component.kilograms *= 0.5;
        }
        retained.internalEnergyJoules *= 0.5;
        auto appended = retained;
        *upper = middle;
        appended.extent.cornersMeters[lower - corners.begin()] = middle;
        geometry.points.push_back(std::move(appended));
        geometry.layerByPoint.push_back(geometry.layerByPoint[owner]);
    }
    require(geometry.points.size() == originalCount + ownerCount, "unexpected S06 edge owner count");
    return middle;
}

void checkTransverseEdges() {
    auto geometry = productionControlGeometry();
    // Owners 151 and 181 share one outer edge and its inner opposite vertex. The second fan
    // bisects all four children across the face. Both inserted vertices now admit local pairings.
    const auto [inner, opposite, first, second] = geometry.points.at(151).extent.cornersMeters;
    const auto middle = splitEdge(geometry, first, second, 2);
    splitEdge(geometry, inner, middle, 4);
    planetArchive::Archive archive{{1, 42, 1, 0, 0},
                                   checked(world::assembleMaterialFields(geometry.points, 2)),
                                   simulation::time::deepTimeBoundary(1, stepCount).value(),
                                   std::move(geometry.layerByPoint),
                                   {}};
    const auto restored = checked(planetRestoration::decode(checked(planetArchive::encodeArchive(archive)), 2, 1));
    archive.metadata.originRunIdentity = restored.runIdentity;
    require(checked(planetRestoration::encode(restored)) == checked(planetArchive::encodeArchive(archive)),
            "restoration changed two transverse bisections of a shared outer face");
}

planetArchive::Archive partitionedPlanet() {
    using enum world::MaterialFieldQuantity;
    auto geometry = productionControlGeometry();
    const auto middle = splitEdge(geometry, {}, geometry.points.front().extent.cornersMeters[1], 5);
    splitEdge(geometry, {}, middle, 5);
    for (auto& point : geometry.points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner.coordinateX *= 1 + 0x1p-14;
        }
        // Prescribed instantaneous v(x) = rate * x. The physical integration is exercised by planet-restart.
        constexpr double ratePerSecond = 0x1p-20;
        const auto mass = world::componentMassKilograms(point.components);
        const auto derivative = ratePerSecond * mass / world::materialVolumeCubicMeters(point.extent);
        point.momentumKilogramMetersPerSecond = scaleVector(world::volumeCentroid(point.extent), ratePerSecond * mass);
        point.fieldGradients = {{momentumX, 0, {derivative, -0.0, 0}},
                                {momentumY, 0, {0, derivative, 0}},
                                {momentumZ, 0, {0, 0, derivative}}};
    }
    return {{1, 42, 1, 0, 0.125},
            checked(world::assembleMaterialFields(geometry.points, 2)),
            simulation::time::deepTimeBoundary(1, stepCount).value(),
            std::move(geometry.layerByPoint),
            {}};
}

void checkWrongMatter(const planetArchive::Archive& archive) {
    auto faulty = archive;
    auto fields = std::make_shared<world::MaterialFields>(*archive.matter);
    faulty.matter = fields;
    fields->fieldGradients.front().quantity = world::MaterialFieldQuantity::internalEnergy;
    rejects(faulty, "uniform component and internal energy densities");
    *fields = *archive.matter;
    fields->momentumKilogramMetersPerSecond.front() = {1e250, 0, 0};
    rejects(faulty, "Invalid motion integral");
    *fields = *archive.matter;
    // Keep global stocks and the local layer mass unchanged. Siblings still have to inherit the same composition.
    auto& iron = fields->components[fields->componentOffsets[200]].kilograms;
    const double movedKilograms = iron / 1024;
    iron += movedKilograms;
    fields->components[fields->componentOffsets[201]].kilograms -= movedKilograms;
    rejects(faulty, "Inconsistent S09e layer or composition");
    *fields = *archive.matter;
    // Keep global stocks and the local Fe fraction fixed while corrupting two layer totals.
    for (std::size_t component = 0; component < 2; ++component) {
        auto& donor = fields->components[fields->componentOffsets[199] + component].kilograms;
        const double transferred = donor / 4096;
        donor -= transferred;
        fields->components[fields->componentOffsets[100] + component].kilograms += transferred;
    }
    rejects(faulty, "S07 layer 2 retained");
    *fields = *archive.matter;
    fields->internalEnergyJoules[100] += 1e35;
    fields->internalEnergyJoules[199] -= 1e35;
    rejects(faulty, "Restored motion point 100");
    *fields = *archive.matter;
    fields->extents.back().cornersMeters[0].coordinateX += 0.125;
    rejects(faulty, "Incomplete S09e motion edge");
    *fields = *archive.matter;
    // Transfer the missing owner's stock to another point in the same layer to isolate the topology check.
    const auto amounts = world::pointComponents(*archive.matter, fields->extents.size() - 1);
    for (std::size_t component = 0; component < amounts.size(); ++component) {
        fields->components[component].kilograms += amounts[component].kilograms;
    }
    fields->extents.pop_back();
    fields->internalEnergyJoules.pop_back();
    fields->momentumKilogramMetersPerSecond.pop_back();
    fields->componentOffsets.pop_back();
    fields->components.resize(fields->componentOffsets.back());
    fields->fieldGradients.resize(fields->fieldGradientRanges.back().offset);
    fields->fieldGradientRanges.pop_back();
    faulty.layerByPoint.pop_back();
    rejects(faulty, "Incomplete S09e motion edge");
}
} // namespace

void checkRestoredPlanet() {
    checkTransverseEdges();
    checkInitialMotion();
    auto archive = partitionedPlanet();
    const auto bytes = checked(planetArchive::encodeArchive(archive));
    const auto status = checked(planetRestoration::decode(bytes, 1, 1));
    const auto& snapshot = *status.snapshot;
    const auto& restored = snapshot.sample->matter;
    require(status.runIdentity == 2 && snapshot.runIdentity == 2 && status.origin && status.origin->runIdentity == 1 &&
                status.origin->revision == 2 && status.origin->time == archive.time &&
                status.phase == planetRun::Phase::paused && status.targetStep == 1 &&
                status.configuration.mixingAmplitude == archive.metadata.mixingAmplitude,
            "restored planet needs a fresh identity, the original configuration and exact saved boundary");
    const auto count = restored->fields->extents.size();
    require(snapshot.layerByPoint == archive.layerByPoint && snapshot.initialPointCount == 200 && count == 210 &&
                restored->layout.maximumReferences == 27 * count,
            "load must preserve current and initial counts independently and index the full moving inventory");
    require(snapshot.material.belongsTo(restored->fields) && snapshot.material.size() == count &&
                snapshot.mechanics.field->fields == restored->fields && snapshot.mechanics.volumes.size() == count &&
                snapshot.reference.fields == restored->fields && snapshot.motion &&
                snapshot.motion->acceleration.size() == count && snapshot.motion->work.empty() &&
                snapshot.motion->substeps == 0 && !snapshot.lastInterval,
            "the restored columns must share the restored S01 fields without replaying the previous interval");
    archive.metadata.originRunIdentity = status.runIdentity;
    require(checked(planetRestoration::encode(status)) == checked(planetArchive::encodeArchive(archive)),
            "capture after load changed moving inventory, affine field, owner order or exact clock bits");
    auto wrongOrigin = archive;
    wrongOrigin.metadata.surfaceRefinements = 1;
    rejects(wrongOrigin, "800 initial supports");
    auto wrongLayer = archive;
    wrongLayer.layerByPoint[200] = 1;
    rejects(wrongLayer, "Inconsistent S09e layer or composition");
    checkWrongMatter(archive);
}
} // namespace derivean::engine::test
