#include "PlanetChecks.hpp"
#include "PlanetVolumeChecks.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-run/InterfaceVoxel.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <format>
#include <limits>
#include <ratio>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using planetChecks::checked;
using world::Vector3Double;

// Fixed S09c probes. A different initial geometry can move the interface away from its historical voxel.
constexpr Vector3Double site{-2'496'000, 1'872'000, 2'340'000};
constexpr Vector3Double halfShiftedSite{-2'495'999.9375, 1'872'000, 2'340'000};
constexpr Vector3Double shiftedSite{-2'495'999.875, 1'872'000, 2'340'000};
constexpr Vector3Double historicalLower{-2'269'132.875, 1'872'000, 2'340'000};
constexpr Vector3Double historicalUpper{-2'269'132.75, 1'872'000, 2'340'000};
constexpr Vector3Double vacuumSite{7'504'000, 1'872'000, 2'340'000};
constexpr double nativeEdgeMeters = 0.125;

world::SpaceBox centeredCube(Vector3Double center, double edgeMeters) {
    const double halfEdge = edgeMeters / 2;
    return world::planetBox({{-halfEdge, -halfEdge, -halfEdge}, {halfEdge, halfEdge, halfEdge}}, center);
}

double centeredContainmentEdgeMeters(const world::MaterialVolume& owner, Vector3Double center) {
    double edge = std::numeric_limits<double>::infinity();
    // At the cube's furthest corner along a face normal, the plane value decreases by
    // half the cube edge times the sum of the three absolute normal components.
    for (const auto& face : world::volumePlanes(owner)) {
        const auto& [normalX, normalY, normalZ] = face.inward;
        const double normalOneNorm = std::abs(normalX) + std::abs(normalY) + std::abs(normalZ);
        edge = std::min(edge, 2 * world::planeEvaluation(face, center) / normalOneNorm);
    }
    return edge;
}

std::uint32_t printOccupiedPoint(const planetRun::Snapshot& snapshot, Vector3Double position) {
    const auto& matter = snapshot.sample->matter;
    const auto reading = checked(world::readPosition(matter, position));
    require(reading.fields == matter->fields && reading.material.has_value(),
            std::format("no occupied point in this revision at ({:.17g}, {:.17g}, {:.17g}) m", position.coordinateX,
                        position.coordinateY, position.coordinateZ));
    const auto& properties = *reading.material;
    const auto& material = snapshot.material.at(properties.point);
    const auto components = world::pointComponents(*matter->fields, properties.point);
    const auto iron =
        std::ranges::find(components, simulation::thermodynamics::ironComponent, &world::ComponentMass::component);
    require(!components.empty(), "occupied S08 probe has no components");
    const double ironKilograms = iron == components.end() ? 0 : iron->kilograms;
    compare(material.densityKilogramsPerCubicMeter, properties.densityKilogramsPerCubicMeter, "S04 and S01 density");
    compare(material.internalEnergyJoules, matter->fields->internalEnergyJoules.at(properties.point),
            "S04 and S01 energy in J");
    const auto gravity = checked(simulation::gravity::gravityAt(snapshot.mechanics.field, position));
    std::printf("S09c planet | point (%.17g, %.17g, %.17g) m owner %u extent %.17g m^3 rho %.17g kg/m^3 "
                "Fe %.17g %% S04 T %.17g K bulk p %.17g Pa S05 g %.17g m/s^2\n",
                position.coordinateX, position.coordinateY, position.coordinateZ, properties.point,
                properties.volumeCubicMeters, properties.densityKilogramsPerCubicMeter,
                100 * ironKilograms / properties.massKilograms, material.temperatureKelvin, material.pressurePascals,
                world::computeVectorLength(gravity.accelerationMetersPerSecondSquared));
    return properties.point;
}

void measurePointAtSite(const world::MatterView& matter, std::uint32_t owner) {
    constexpr unsigned repetitions = 128;
    const auto start = std::chrono::steady_clock::now();
    std::uint64_t ownerSum = 0;
    for (unsigned repetition = 0; repetition < repetitions; ++repetition) {
        ownerSum += checked(world::readPosition(matter, site)).material.value().point;
    }
    const auto elapsed = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - start).count();
    require(ownerSum == repetitions * static_cast<std::uint64_t>(owner), "repeated S01 point owner checksum changed");
    std::printf("S09c planet | A indexed S01 point %.3f us mean over %u reads\n", elapsed / repetitions, repetitions);
}

void checkInterior(const planetRun::Snapshot& snapshot) {
    const auto& matter = snapshot.sample->matter;
    const auto owner = printOccupiedPoint(snapshot, site);
    const auto halfShiftedOwner = printOccupiedPoint(snapshot, halfShiftedSite);
    const auto shiftedOwner = printOccupiedPoint(snapshot, shiftedSite);
    require(owner == halfShiftedOwner,
            std::format("site A changed owner from {} to {} on a 0.0625 m shift", owner, halfShiftedOwner));
    require(owner == shiftedOwner,
            std::format("site A changed owner from {} to {} on a 0.125 m shift", owner, shiftedOwner));
    measurePointAtSite(matter, owner);
    const auto containmentEdge = centeredContainmentEdgeMeters(matter->fields->extents.at(owner), site);
    require(containmentEdge > 2, std::format("site A only contains a centered {:.17g} m cube", containmentEdge));
    std::printf("S09c planet | A containing tetrahedron limits a centered axis-aligned cube to %.17g m edge\n",
                containmentEdge);
    const auto local = preparePlanetVolume(matter, centeredCube(site, 2), "A");
    checkPlanetVolume(matter, local, centeredCube(site, 1), 1, {owner}, "A");
    checkPlanetVolume(matter, local, centeredCube(site, nativeEdgeMeters), nativeEdgeMeters, {owner}, "A fine");
    checkPlanetVolume(matter, local, centeredCube(halfShiftedSite, nativeEdgeMeters), nativeEdgeMeters, {owner},
                      "A half-voxel shift");
    checkPlanetVolume(matter, local, centeredCube(shiftedSite, nativeEdgeMeters), nativeEdgeMeters, {owner},
                      "A shifted");
}

void checkInterface(const planetRun::Snapshot& snapshot) {
    const auto& matter = snapshot.sample->matter;
    const auto box = planetChecks::interfaceVoxel(snapshot, site);
    const auto interfaceLower = box.lowerMeters;
    const Vector3Double interfaceUpper{box.upperMeters.coordinateX, site.coordinateY, site.coordinateZ};
    const auto left = printOccupiedPoint(snapshot, interfaceLower);
    const auto right = printOccupiedPoint(snapshot, interfaceUpper);
    require(left != right, std::format("the two interface probes resolved owner {}", left));
    const auto& leftMaterial = snapshot.material.at(left);
    const auto& rightMaterial = snapshot.material.at(right);
    require(leftMaterial.temperatureKelvin != rightMaterial.temperatureKelvin &&
                leftMaterial.pressurePascals != rightMaterial.pressurePascals,
            std::format("internal interface owners {} and {} must have distinct S04 temperatures and bulk pressures",
                        left, right));
    const auto index = voxelGrid::voxelIndexAt(interfaceLower);
    require(index.has_value(), "the interface probe has no native voxel address");
    const auto local = preparePlanetVolume(matter, centeredCube(interfaceLower, 2), "internal interface");
    const auto [firstOwner, secondOwner] = std::minmax(left, right);
    std::printf("S09c planet | internal interface voxel (%lld, %lld, %lld) from owner %u to %u along +X\n",
                static_cast<long long>(index->coordinateX), static_cast<long long>(index->coordinateY),
                static_cast<long long>(index->coordinateZ), left, right);
    checkPlanetVolume(matter, local, box, nativeEdgeMeters, {firstOwner, secondOwner}, "internal interface");
}

void checkVacuum(const world::MatterView& matter) {
    const auto vacuum = checked(world::readPosition(matter, vacuumSite));
    require(vacuum.fields == matter->fields && !vacuum.material, "vacuum probe has a material owner");
    std::puts("S09c planet | vacuum has no S01 owner and no S04 state");
    const auto emptyLocal = preparePlanetVolume(matter, centeredCube(vacuumSite, 2), "vacuum");
    checkPlanetVolume(matter, emptyLocal, centeredCube(vacuumSite, nativeEdgeMeters), nativeEdgeMeters, {}, "vacuum");
}

constexpr planetRun::Configuration configuration{42, 1, 14'415'511'680'000'000, 0};

planetRun::Status checkBoundary(const planetRun::PlanetRun& run, std::uint64_t step) {
    const auto status = planetChecks::settled(run, planetRun::Phase::paused, std::chrono::seconds{300});
    const auto& snapshot = *status.snapshot;
    const auto& sample = *snapshot.sample;
    const auto& fields = sample.matter->fields;
    planetChecks::checkTime(sample.time, step, configuration.stepCount);
    require(status.configuration == configuration && status.targetStep == step &&
                snapshot.runIdentity == status.runIdentity && fields->revision == step + 1,
            std::format("seed 42 step {} must retain the active run and matter revision {}", step, step + 1));
    const auto volumeCount = fields->extents.size();
    require(snapshot.initialPointCount == 800 && (step == 0 ? volumeCount == 800 : volumeCount >= 800),
            std::format("seed 42 step {} has {} initial and {} current volumes, expected 800 at formation", step,
                        snapshot.initialPointCount, volumeCount));
    require(snapshot.material.belongsTo(fields) && snapshot.material.size() == volumeCount &&
                snapshot.mechanics.field && snapshot.mechanics.field->fields == fields &&
                snapshot.mechanics.field->massesKilograms.size() == volumeCount &&
                snapshot.mechanics.volumes.size() == volumeCount && snapshot.layerByPoint.size() == volumeCount &&
                snapshot.reference.fields == fields && snapshot.motion &&
                snapshot.motion->acceleration.size() == volumeCount && (snapshot.motion->substeps > 0) == (step > 0),
            std::format("seed 42 step {} must retain complete columns for revision {}", step, step + 1));
    std::puts(
        std::format("S09c planet | seed 42 refinement 1 volumes {} initial {} step {}/{} revision {} elapsed {} s",
                    volumeCount, snapshot.initialPointCount, step, configuration.stepCount, fields->revision,
                    sample.time.elapsedSeconds.str())
            .c_str());
    checkInterior(snapshot);
    checkVacuum(sample.matter);
    std::puts("S09c planet | fixed probes at the historical 81bbe54f interface");
    printOccupiedPoint(snapshot, historicalLower);
    printOccupiedPoint(snapshot, historicalUpper);
    if (step == 0) {
        // The mixed crop uses the thermal owners at formation, before momentum acquires a gradient.
        checkInterface(snapshot);
    }
    require(run.read().snapshot == status.snapshot, "reads replaced the paused planet snapshot");
    return status;
}
} // namespace

bool checkSpatialPlanet() try {
    planetRun::PlanetRun run;
    planetChecks::accept(run.start(configuration));
    const auto formation = checkBoundary(run, 0);
    planetChecks::accept(run.advance(5));
    const auto moved = checkBoundary(run, 5);
    const auto& before = formation.snapshot->sample->matter;
    const auto& after = moved.snapshot->sample->matter;
    const auto start = checked(world::readPosition(before, site));
    const auto end = checked(world::readPosition(after, site));
    require(formation.runIdentity == moved.runIdentity && start.material && end.material && start.sample &&
                end.sample && start.sample->velocityMetersPerSecond == world::Vector3Double{} &&
                end.sample->velocityMetersPerSecond && end.sample->velocityMetersPerSecond != world::Vector3Double{} &&
                before->fields->extents.at(start.material->point).cornersMeters !=
                    after->fields->extents.at(end.material->point).cornersMeters,
            "seed 42 site A must sample moving material on its new support after five 10 s steps");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09c planet failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test::spatialAccuracy
