#include "voxel-terrain/Contracts.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "gravity/fn/Gravity.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/service/LocalTerrainControl.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-view/fn/VoxelView.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <map>
#include <thread>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace control = engine::test::voxelControl;
namespace collision = engine::voxelCollision;
namespace grid = engine::voxelGrid;
namespace view = engine::voxelView;
using namespace std::chrono_literals;

constexpr world::Vector3Double shift{-0.5, 0, 0};
constexpr world::Vector3Double middleOfLeftFront{-0.3125, 0, 0.5625};

ControlMaterial exposeGap(world::MatterView current) {
    auto points = assignMaterial(control::separatedLayers());
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = world::addVectors(corner, shift);
        }
    }
    const auto layout = current->layout;
    const auto result = simulation::commitMatter(current, points, layout);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return readMaterial(std::move(current));
}

LocalTerrainControl::Snapshot snapshotOf(const ControlMaterial& material, unsigned step) {
    using Store = engine::seededPlanet::Store;
    const auto time = simulation::time::deepTimeBoundary(step, 8).value();
    const auto sample = std::make_shared<const Store::Sample>(Store::Sample{material.matter, time, {}});
    auto gravity = checked(simulation::gravity::assembleGravityField(material.matter->fields)
                               .and_then(simulation::gravity::gravityMechanics));
    auto reference = checked(world::measureSurfaceReference(material.matter));
    engine::planetRun::MaterialColumn::States states(material.column->begin(), material.column->end());
    std::vector<std::size_t> layers(states.size());
    return std::make_shared<const engine::planetRun::Snapshot>(1, sample, std::move(states), std::move(gravity),
                                                               std::move(layers), std::move(reference));
}

void accept(const LocalTerrainControl::Result& result) {
    require(result.has_value(), result ? "" : result.error());
}

LocalTerrainControl::Frame readyFrame(LocalTerrainControl& terrain, const LocalTerrainControl::Snapshot& snapshot) {
    using Clock = std::chrono::steady_clock;
    const auto deadline = Clock::now() + 30s;
    for (;;) {
        terrain.update(snapshot, viewport);
        const auto frame = terrain.frame();
        require(frame && frame->error.empty(), frame ? frame->error : "missing local terrain publication");
        if (frame->phase == LocalTerrainPhase::ready) {
            require(frame->snapshot == snapshot && frame->terrain && frame->terrain->collision && frame->appearance &&
                        frame->terrain->source.revision == engine::planetRun::describeRevision(*snapshot) &&
                        frame->terrain->source.matter == snapshot->sample->matter &&
                        frame->terrain->source.material.get() == &snapshot->material,
                    "ready app frame mixed the published revision, clock, matter, S04 column, image or Jolt");
            return frame;
        }
        require(Clock::now() < deadline, "timed out waiting for the app to publish terrain and appearance");
        std::this_thread::sleep_for(1ms);
    }
}

std::map<grid::VoxelIndex, std::uint64_t> textureTable(const LocalTerrainFrame& frame) {
    std::map<grid::VoxelIndex, std::uint64_t> textures;
    for (const auto& region : frame.terrain->regions) {
        require(region.product && region.product->geometry, "complete region frame has missing geometry");
        const auto& geometry = *region.product->geometry;
        require(geometry.matter == frame.snapshot->sample->matter, "frame geometry came from a different revision");
        for (const auto& voxel : geometry.voxels) {
            if (voxel.exposedFaces) {
                const auto appearance =
                    checked(render::projectVoxelMaterial(geometry, voxel, frame.snapshot->material));
                require(appearance && textures.emplace(voxel.index, appearance->textureIdentifier).second,
                        "exposed native voxel does not have one unique texture assignment");
            }
        }
    }
    return textures;
}

view::Ray rayAt(const LocalTerrainFrame& frame, world::Vector3Double positionMeters) {
    const auto clip = view::clipPosition(*frame.projection, positionMeters);
    return checked(view::cameraRay(*frame.projection, (1 + clip.coordinateX) / 2, (1 - clip.coordinateY) / 2));
}

void checkSelection(LocalTerrainControl& terrain, const LocalTerrainControl::Frame& submitted,
                    const LocalTerrainControl::Snapshot& latest, world::Vector3Double expectedMeters) {
    accept(terrain.pick(submitted, rayAt(*submitted, expectedMeters)));
    terrain.update(latest, viewport);
    const auto frame = terrain.frame();
    require(frame && frame->snapshot == submitted->snapshot && frame->terrain == submitted->terrain &&
                frame->selection && frame->reading && frame->reading->material && frame->reading->state,
            "pick or inspector did not use the submitted local revision");
    const auto expectedVoxel = grid::voxelIndexAt({expectedMeters.coordinateX, 0.0625, expectedMeters.coordinateZ});
    require(expectedVoxel && frame->selection->voxel == *expectedVoxel &&
                frame->selection->face == grid::VoxelFace::negativeY && !frame->selection->hasVerifiedSupport,
            "pick selected a different planet voxel or supplied unverified support");
    const double selectionErrorMeters =
        world::computeVectorLength(world::subtractVectors(frame->selection->positionMeters, expectedMeters));
    const double readingErrorMeters =
        world::computeVectorLength(world::subtractVectors(frame->reading->positionMeters, expectedMeters));
    // Jolt converts coordinates through binary32 over the four-metre ray. S01 and the camera use binary64.
    requireNear(selectionErrorMeters, 0, 4e-6, "selected Jolt face position error (m)");
    requireNear(readingErrorMeters, 0, 1e-14, "authoritative inspector position error (m)");
    std::printf("[voxel-terrain] selected (%g, %g, %g) m | Jolt error %.3g m | S01 inspector error %.3g m\n",
                expectedMeters.coordinateX, expectedMeters.coordinateY, expectedMeters.coordinateZ,
                selectionErrorMeters, readingErrorMeters);
    const auto& state = frame->snapshot->material.at(frame->reading->material->point);
    require(frame->reading->state->temperatureKelvin == state.temperatureKelvin &&
                frame->reading->state->pressurePascals == state.pressurePascals,
            "the inspector read an unrelated thermodynamic column");
}

Image measureFrame(render::device::GraphicsDevice& graphics, const LocalTerrainFrame& frame, bool hasGap) {
    auto image = draw(graphics, frame.appearance, *frame.projection, frame.lighting);
    const auto background = pixel(image, 0, 0);
    for (const double horizontalMeters : {-0.3125, 0.3125}) {
        for (const double heightMeters : {0.1875, 0.5625, 0.8125}) {
            const bool occupied = !hasGap || heightMeters != 0.5625;
            const world::Vector3Double positionMeters{horizontalMeters, 0, heightMeters};
            const auto ray = rayAt(frame, positionMeters);
            const auto contact = view::pick(ray, frame.terrain->collision.get()).matter;
            require(contact.status == (occupied ? collision::CollisionStatus::hit : collision::CollisionStatus::clear),
                    "Jolt did not report current occupancy on both sides of the region edge");
            require((pixelAt(image, *frame.projection, positionMeters) != background) == occupied,
                    "the GPU image did not show current occupancy on both sides of the region edge");
        }
    }
    auto plane = simulation::test::frontSection(1, 0.5);
    plane.originMeters.coordinateX = -0.5;
    const auto section = checked(world::readSection(frame.snapshot->sample->matter, plane));
    double areaSquareMeters = 0;
    for (const auto& patch : section.patches) {
        areaSquareMeters += patch.areaSquareMeters;
    }
    requireNear(areaSquareMeters, hasGap ? 0.5 : 1, 1e-13, "confirmed S01 section area (m²)");
    std::printf("[voxel-terrain] revision %llu | %zu regions, %zu faces, cut %.2f m² | geometry %.3f ms | Jolt %.3f ms"
                " | appearance %.3f ms\n",
                static_cast<unsigned long long>(frame.terrain->source.revision.revision),
                frame.terrain->metrics.readyRegionCount, frame.terrain->metrics.surfaceFaceCount, areaSquareMeters,
                frame.terrain->metrics.geometryMilliseconds, frame.terrain->metrics.collisionMilliseconds,
                frame.appearanceMilliseconds);
    return image;
}
} // namespace

void checkPublishedRevision(render::device::GraphicsDevice& graphics) {
    const auto covered = readMaterial(control::commit(assignMaterial(control::separatedLayers(true)), shift));
    const auto exposed = exposeGap(covered.matter);
    const auto previous = snapshotOf(covered, 0);
    const auto latest = snapshotOf(exposed, 1);
    const auto previousRevision = covered.matter->fields->revision;
    const auto latestRevision = exposed.matter->fields->revision;
    require(latestRevision == previousRevision + 1, "changed occupancy must come from the next committed revision");

    LocalTerrainControl terrain;
    const view::View camera{{0, 0.5, 0.5}, {0, 0, 1}, {}, 0, 0, 1.5};
    accept(terrain.enter(camera, viewport, true));
    const auto first = readyFrame(terrain, previous);
    const auto firstImage = measureFrame(graphics, *first, false);
    checkSelection(terrain, first, previous, middleOfLeftFront);
    const auto selectedBeforeReplacement = terrain.frame();

    // The first update can request the next revision, but cannot yet publish the asynchronous appearance.
    terrain.update(latest, viewport);
    const auto stale = terrain.frame();
    require(stale && stale->phase == LocalTerrainPhase::stale && stale->requestedRevision == latestRevision &&
                stale->snapshot == previous && stale->terrain == first->terrain &&
                stale->appearance == first->appearance && stale->selection && stale->reading &&
                stale->selection->voxel == selectedBeforeReplacement->selection->voxel &&
                stale->reading->positionMeters == selectedBeforeReplacement->reading->positionMeters,
            "replacement detached the old image, selection or reading from its committed revision before completion");
    requireSameImage(firstImage, measureFrame(graphics, *stale, false));

    const auto second = readyFrame(terrain, latest);
    require(second->selectionIdentity == stale->selectionIdentity && !second->selection && !second->reading &&
                second->terrain->collision != stale->terrain->collision,
            "new revision retained an old reading, pick or collision");
    const auto stalePick = terrain.pick(stale, rayAt(*stale, middleOfLeftFront));
    require(!stalePick && stalePick.error() == "The local terrain view has changed. Wait for the next image.",
            "an old submitted frame was selectable after the new revision became ready");
    const auto gapPick = terrain.pick(second, rayAt(*second, middleOfLeftFront));
    require(!gapPick && gapPick.error() == "No visible voxel at that location.",
            "selection hit a voxel in the new gap");
    constexpr world::Vector3Double bottomOfLeftFront{-0.3125, 0, 0.1875};
    checkSelection(terrain, second, latest, bottomOfLeftFront);
    const auto secondImage = measureFrame(graphics, *second, true);
    saveImage(firstImage, "revision-covered", graphics);
    saveImage(secondImage, "revision-exposed", graphics);

    accept(terrain.changeCamera(checked(view::pan(camera, -0.125, 0)), viewport));
    const auto shifted = readyFrame(terrain, latest);
    require(shifted->projection->originMeters.coordinateX == second->projection->originMeters.coordinateX - 1,
            "panning across zero did not move the production render origin by one metre");
    checkSelection(terrain, shifted, latest, bottomOfLeftFront);
    (void)measureFrame(graphics, *shifted, true);

    terrain.leave();
    accept(terrain.enter(camera, viewport, true));
    const auto returned = readyFrame(terrain, latest);
    require(textureTable(*second) == textureTable(*returned), "returning changed the region texture table");
    requireSameImage(secondImage, measureFrame(graphics, *returned, true));
}
} // namespace derivean::application::test::voxelTerrain
