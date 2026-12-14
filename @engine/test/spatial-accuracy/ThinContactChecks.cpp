#include "ThinContactChecks.hpp"

#include "SpatialReadingFixtures.hpp"
#include "flux/FluxSettlementChecks.hpp"
#include "interval/fn/Intervals.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-archive/fn/PlanetArchive.hpp"
#include "refinement-flux/fn/ResolveRefinementFluxes.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::engine::test::spatialAccuracy {
namespace {
using namespace fixtures;
namespace clock = simulation::time;
namespace interval = simulation::interval;
namespace transfer = simulation::transfer;
constexpr double voxelEdgeMeters = voxelGrid::VoxelEdgeMeters;
constexpr double heatRateJoulesPerSquareMeterSecond = 32;
constexpr unsigned durationSeconds = 2;
constexpr double volumeToleranceCubicMeters = 1e-17;
constexpr double energyToleranceJoules = 1e-12;

ThinContactBody makeThinContactBody(double gapMeters) {
    const auto lower =
        world::planetBox({{}, {voxelEdgeMeters, voxelEdgeMeters, lowerThicknessMeters}}, thinContactOriginMeters);
    const double upperStartMeters = lowerThicknessMeters + gapMeters;
    constexpr double upperStartXMeters = 0.015625;
    const auto upper = world::planetBox(
        {{upperStartXMeters, 0, upperStartMeters},
         {upperStartXMeters + thinWidthMeters, voxelEdgeMeters, upperStartMeters + thinThicknessMeters}},
        thinContactOriginMeters);
    // The thin layer's width and thickness are prescribed geometry. Its stock comes from its actual stored volume.
    const auto material = [](std::uint32_t component, double density, double energyDensity) {
        return [=](const world::MaterialVolume& extent) {
            const double volume = world::materialVolumeCubicMeters(extent);
            return world::MaterialPointInput{extent, {{component, density * volume}}, energyDensity * volume, {}};
        };
    };
    std::vector<world::MaterialPointInput> volumes;
    appendBox(volumes, lower,
              material(lowerLayerComponent, lowerDensityKilogramsPerCubicMeter, lowerEnergyJoulesPerCubicMeter));
    appendBox(volumes, upper,
              material(upperLayerComponent, upperDensityKilogramsPerCubicMeter, upperEnergyJoulesPerCubicMeter));
    const auto coverage =
        world::planetBox({{-0.125, -0.125, -0.015625}, {0.5, 0.25, 0.234375}}, thinContactOriginMeters);
    return {checked(world::makeMatterView(volumes, 41, {coverage, 0.0625, 4096}), "build thin-layer body"), lower,
            upper};
}

std::uint32_t layerAt(const world::MatterView& matter, std::uint32_t point) {
    return world::pointComponents(*matter->fields, point).front().component;
}

ThinContactBody refineThinSide(const ThinContactBody& body) {
    std::vector<std::uint32_t> faceOwners;
    for (std::uint32_t point = 0; point < body.matter->fields->extents.size(); ++point) {
        const auto& corners = body.matter->fields->extents[point].cornersMeters;
        if (layerAt(body.matter, point) == upperLayerComponent &&
            std::ranges::count_if(corners, [&](const auto& corner) {
                return corner.coordinateZ == body.upper.lowerMeters.coordinateZ;
            }) == 3) {
            faceOwners.push_back(point);
        }
    }
    require(!faceOwners.empty(), "there are no upper face owners to refine");
    // Make the normal scale coarser so the metric selects an exactly representable in-plane edge.
    const auto begin = std::chrono::steady_clock::now();
    const auto refinement = checked(
        world::refineMatter(body.matter, faceOwners,
                            {.angularMomentumOriginMeters = thinContactOriginMeters, .resolutionMeters = {1, 1, 4}}),
        "refine only the thin side of the interface");
    const auto elapsed = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - begin).count();
    require(refinement.work.parentsSplit == faceOwners.size() &&
                refinement.matter->fields->extents.size() > body.matter->fields->extents.size() &&
                refinement.matter->fields->revision == body.matter->fields->revision,
            "private S09e restriction did not subdivide the upper side at the original physical time");
    std::printf("thin contact refinement | owners %zu -> %zu, %zu parents, %zu peak candidate bytes, %.1f µs\n",
                body.matter->fields->extents.size(), refinement.matter->fields->extents.size(),
                refinement.work.parentsSplit, refinement.work.peakCandidateBytes, elapsed);
    return {refinement.matter, body.lower, body.upper};
}

void checkProjection(const ThinContactBody& body) {
    const auto index = voxelGrid::voxelIndexAt(thinContactOriginMeters).value();
    const voxelGrid::VoxelBox box{index, {index.coordinateX + 1, index.coordinateY + 1, index.coordinateZ + 1}};
    const auto projection = checked(voxelGrid::buildGeometry(body.matter, box), "project the combined layers");
    const auto* voxel = voxelGrid::findVoxel(*projection, index);
    require(projection->matter == body.matter && voxel && projection->voxels.size() == 1,
            "the two layers should contribute a single occupied voxel from the same view");
    using enum voxelGrid::VoxelFace;
    for (const auto face : {negativeX, positiveX, negativeY, positiveY, negativeZ, positiveZ}) {
        require(voxelGrid::hasFace(*voxel, face), "projection should expose only the cube's exterior faces");
    }

    std::array<double, 2> volumeByLayer{};
    for (const auto& contribution : voxelGrid::volumeContributions(*projection, *voxel)) {
        volumeByLayer.at(layerAt(body.matter, contribution.point) - lowerLayerComponent) +=
            contribution.occupiedCubicMeters;
    }
    const double voxelCubicMeters = voxelEdgeMeters * voxelEdgeMeters * voxelEdgeMeters;
    compare(volumeByLayer[0], world::boxVolume(body.lower), volumeToleranceCubicMeters,
            "lower voxel contribution (m³)");
    compare(volumeByLayer[1], world::boxVolume(body.upper), volumeToleranceCubicMeters, "thin voxel contribution (m³)");
    require(volumeByLayer[0] < voxelCubicMeters / 2 && volumeByLayer[1] < voxelCubicMeters / 2,
            "each layer should be below the voxel's individual occupancy threshold");
    const auto surrounding = checked(
        world::readAnalyticVolume(body.matter, {thinContactOriginMeters, voxelGrid::voxelCornerMeters(box.upper)}),
        "read the entire voxel neighbourhood");
    require(surrounding.fields == body.matter->fields && surrounding.components.size() == 2 &&
                surrounding.components[0].component == lowerLayerComponent &&
                surrounding.components[1].component == upperLayerComponent,
            "physical neighbourhood lost one material layer");
    compare(surrounding.queryCubicMeters, voxelCubicMeters, 0, "voxel neighbourhood volume (m³)");
    compare(surrounding.occupiedCubicMeters, volumeByLayer[0] + volumeByLayer[1], volumeToleranceCubicMeters,
            "matter found inside the neighbourhood (m³)");
    compare(surrounding.components[0].kilograms, world::boxVolume(body.lower) * lowerDensityKilogramsPerCubicMeter,
            1e-13, "lower mass (kg)");
    compare(surrounding.components[1].kilograms, world::boxVolume(body.upper) * upperDensityKilogramsPerCubicMeter,
            1e-13, "thin-layer mass (kg)");
}

planetArchive::Archive makeArchive(const world::MatterView& matter, const clock::SampleTime& time) {
    std::vector<std::size_t> layers;
    layers.reserve(matter->fields->extents.size());
    for (std::uint32_t point = 0; point < matter->fields->extents.size(); ++point) {
        layers.push_back(layerAt(matter, point) - lowerLayerComponent);
    }
    return {{11, 42, 1, 0}, matter->fields, time, std::move(layers), {}};
}

world::MatterView settle(const ThinContactBody& body, const clock::PreparedSample& prepared) {
    const auto root = interval::rootInterval(body.matter->fields->revision);
    const auto firstHalf = interval::intervalPart(root, 0, 2).value();
    const auto secondHalf = interval::intervalPart(root, 1, 2).value();
    std::vector<transfer::RefinementFlux> proposals;
    for (std::uint32_t upper = 0; upper < body.matter->fields->extents.size(); ++upper) {
        if (layerAt(body.matter, upper) != upperLayerComponent) {
            continue;
        }
        for (std::uint32_t lower = 0; lower < body.matter->fields->extents.size(); ++lower) {
            if (layerAt(body.matter, lower) == lowerLayerComponent) {
                // Both banks are inside the broad search. Exact common area still decides whether they exchange.
                for (const auto& half : {firstHalf, secondHalf}) {
                    proposals.push_back({upper, lower, half, root, {}, heatRateJoulesPerSquareMeterSecond});
                }
            }
        }
    }
    const auto result = checked(transfer::resolveRefinementFluxes(body.matter, root, prepared.physical, proposals),
                                "settle the prescribed energy rate on the common face");
    const bool touching = body.lower.upperMeters.coordinateZ == body.upper.lowerMeters.coordinateZ;
    const auto span = world::subtractVectors(body.upper.upperMeters, body.upper.lowerMeters);
    const double expectedJoules =
        touching ? span.coordinateX * span.coordinateY * durationSeconds * heatRateJoulesPerSquareMeterSecond : 0;
    require(result.empty() == !touching, "settlement did not follow actual contact topology");
    if (result.empty()) {
        std::puts("thin contact settlement | zero transfer across the open gap");
        return body.matter;
    }
    const auto updated = flux::applyFluxReplacements(body.matter, result);
    double maximumEnergyErrorJoules = 0;
    for (const auto& [box, sign] : {std::pair{body.lower, 1}, std::pair{body.upper, -1}}) {
        const auto before = checked(world::readAnalyticVolume(body.matter, box), "read stock before settlement");
        const auto after = checked(world::readAnalyticVolume(updated, box), "read stock after settlement");
        const double changeJoules = after.internalEnergyJoules - before.internalEnergyJoules;
        compare(changeJoules, sign * expectedJoules, energyToleranceJoules,
                "energy gain or loss over the two substeps (J)");
        maximumEnergyErrorJoules = std::max(maximumEnergyErrorJoules, std::abs(changeJoules - sign * expectedJoules));
        require(before.components == after.components &&
                    before.momentumKilogramMetersPerSecond == after.momentumKilogramMetersPerSecond &&
                    before.occupiedCubicMeters == after.occupiedCubicMeters,
                "an energy-only transfer changed mass, momentum or occupied volume");
    }
    std::printf("thin contact settlement | analytic %.12f J, maximum stock error %.3g J\n", expectedJoules,
                maximumEnergyErrorJoules);
    return updated;
}

void checkRestart(const ThinContactBody& body, std::size_t patches, const clock::SampleTime& time,
                  const clock::PreparedSample& prepared) {
    const auto encoded = checked(planetArchive::encodeArchive(makeArchive(body.matter, time)), "save the v2 control");
    const auto index = voxelGrid::voxelIndexAt(thinContactOriginMeters).value();
    const voxelGrid::VoxelBox away{{index.coordinateX + 2, index.coordinateY, index.coordinateZ},
                                   {index.coordinateX + 3, index.coordinateY + 1, index.coordinateZ + 1}};
    const auto distantView = checked(voxelGrid::buildGeometry(body.matter, away), "look away from both layers");
    require(distantView->matter == body.matter && distantView->voxels.empty(), "the away view includes the thin body");
    const auto whileAway = settle(body, prepared);
    require(encoded ==
                checked(planetArchive::encodeArchive(makeArchive(body.matter, time)), "check the observed source"),
            "observation or uncommitted settlement modified the original state");
    const auto archive = checked(planetArchive::decodeArchive(encoded), "load the v2 control");
    const auto unindexed =
        std::make_shared<const world::MatterSnapshot>(world::MatterSnapshot{archive.matter, body.matter->layout, {}});
    const ThinContactBody restored{
        checked(world::rebuildIndex(unindexed, body.matter->layout), "rebuild the derived index after restore"),
        body.lower, body.upper};
    require(archive.time == time && archive.layerByPoint == makeArchive(restored.matter, time).layerByPoint &&
                checked(planetArchive::encodeArchive(archive), "round-trip v2 bytes") == encoded,
            "v2 round trip changed the clock, material fields or layer links");
    require(checkThinContactReadings(restored) == patches, "recovery changed the common face partition");
    checkProjection(restored);
    const auto restoredStep = clock::prepareDayTimeSample(archive.time, durationSeconds).value();
    const auto resumed = settle(restored, restoredStep);
    require(
        checked(planetArchive::encodeArchive(makeArchive(whileAway, prepared.after)), "encode uninterrupted result") ==
            checked(planetArchive::encodeArchive(makeArchive(resumed, restoredStep.after)), "encode restored result"),
        "restored settlement changed physical bits at the same time");
    std::printf("thin contact v2 | revision %llu at %s s, %zu bytes, bitwise continued over %u s\n",
                static_cast<unsigned long long>(body.matter->fields->revision), time.elapsedSeconds.str().c_str(),
                encoded.size(), durationSeconds);
}
} // namespace

void checkThinContactStability() {
    const auto time = clock::enterDayTime(clock::deepTimeBoundary(16, 16).value()).value();
    const auto prepared = clock::prepareDayTimeSample(time, durationSeconds).value();
    for (const double gapMeters : {0.0, 0.015625}) {
        const auto original = makeThinContactBody(gapMeters);
        const auto originalPatches = checkThinContactReadings(original);
        checkProjection(original);
        settle(original, prepared);
        const auto refined = refineThinSide(original);
        const auto refinedPatches = checkThinContactReadings(refined);
        const auto refinedAgain = refineThinSide(refined);
        const auto finalPatches = checkThinContactReadings(refinedAgain);
        require(gapMeters == 0
                    ? originalPatches > 0 && refinedPatches > originalPatches && finalPatches > refinedPatches
                    : originalPatches == 0 && refinedPatches == 0 && finalPatches == 0,
                std::format("common face patches after repeated splits: {} -> {} -> {}, gap {} m", originalPatches,
                            refinedPatches, finalPatches, gapMeters));
        checkProjection(refined);
        checkProjection(refinedAgain);
        checkRestart(refinedAgain, finalPatches, time, prepared);
        std::printf("thin contact | common patches %zu -> %zu -> %zu, 1 projected 0.125 m voxel\n", originalPatches,
                    refinedPatches, finalPatches);
    }
}
} // namespace derivean::engine::test::spatialAccuracy
