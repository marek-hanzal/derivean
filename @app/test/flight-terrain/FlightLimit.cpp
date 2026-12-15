#include "flight-terrain/FlightLimit.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "flight-terrain/FlightImages.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace streaming = engine::terrainStream;

void compareSurfaceLimit(GraphicsDevice& graphics, const streaming::TerrainStream::Snapshot& snapshot,
                         const FlightView& view, std::optional<engine::voxelGrid::VoxelIndex> target) {
    streaming::TerrainStream stream;
    engine::test::planetChecks::accept(stream.request(snapshot, view));
    std::shared_ptr<const streaming::TerrainFrame> frame;
    engine::test::waitUntil("timed out waiting for the surface limit", [&] {
        const auto status = stream.read();
        require(status.error.empty(), status.error);
        frame = status.frame;
        return !status.pending && frame && frame->snapshot == snapshot && frame->view == view;
    });
    const auto& coverage = *frame->coverage;
    const auto selection = checked(engine::terrainDetail::selectDetail(coverage, view));
    auto tiles = frame->surface->tiles;
    if (!target && !frame->surface->budgetExceeded) {
        require(tiles.size() == selection.surfaceTiles.size(), "incomplete surface without a budget indication");
        return;
    }
    const auto missing = target ? std::ranges::find(selection.surfaceTiles, *target)
                                : std::ranges::find_if(selection.surfaceTiles, [&](auto lower) {
                                      return !std::ranges::binary_search(tiles, lower, {}, [](const auto& tile) {
                                          return tile->box.lower;
                                      });
                                  });
    require(missing != selection.surfaceTiles.end(), "no omitted tile at the surface limit");
    const auto admitted = std::erase_if(tiles, [&](const auto& current) {
        return current->box.lower == *missing;
    });
    if (target) {
        require(admitted == 1, "the 145 m inclined control lost its visible tile");
    }
    const auto displayed = checked(
        render::prepareFlightTerrain(coverage, frame->visibleRegions, frame->nativeFrame.get(), nullptr, tiles));
    tiles.push_back(surfaceTile(coverage, *missing));
    const auto reference = checked(render::prepareFlightTerrain(coverage, frame->visibleRegions,
                                                                frame->nativeFrame.get(), displayed.get(), tiles));
    const auto stellar = checked(engine::planetaryLight::evaluate(view.revision)).light;
    const render::VoxelLighting illumination{
        stellar.irradianceWattsPerSquareMeter, stellar.towardStar, 100000, stellar.distanceMeters, false,
        render::stellarReflectionExposure};
    // Change only the selected tile. Verify that every changed pixel survives a tight offset crop.
    const auto coarse = renderImage(graphics, view, *displayed, illumination);
    const auto detailed = renderImage(graphics, view, *reference, illumination);
    int left = coarse->w, top = coarse->h, right = 0, bottom = 0;
    unsigned changed = 0;
    comparePixels(view, coarse, detailed, [&](int column, int row, Color first, Color second) {
        if (first != second) {
            ++changed;
            left = std::min(left, column);
            top = std::min(top, row);
            right = std::max(right, column);
            bottom = std::max(bottom, row);
        }
    });
    std::printf("[flight-limit] %ux%u | %s | %u changed pixels\n", view.viewport.widthPixels,
                view.viewport.heightPixels, target ? "incline" : "horizon", changed);
    if (target) {
        require(changed > 0, "the 145 m control tile made no visible difference");
        auto crop = view;
        crop.viewport = {static_cast<unsigned>(left), static_cast<unsigned>(top),
                         static_cast<unsigned>(right - left + 1), static_cast<unsigned>(bottom - top + 1)};
        unsigned cropped = 0;
        comparePixels(crop, coarse, detailed, [&](int, int, Color first, Color second) {
            cropped += first != second;
        });
        require(cropped == changed, "offset flight viewport missed changes inside the measured rectangle");
    }
}

void compareInclinedLimit(GraphicsDevice& graphics) {
    const world::MaterialVolume support{{Vector3Double{-1024, -1024, 1028.03125},
                                         Vector3Double{2048, -1024, 1028.03125},
                                         Vector3Double{-1024, 2048, -2043.96875}, Vector3Double{2, 2, 2048}}};
    const auto source = makeSource({engine::test::voxelControl::uniformMatter(support, 0)}, 1, 1800);
    using Sample = engine::seededPlanet::Store::Sample;
    const auto snapshot = std::make_shared<const engine::planetRun::Snapshot>(
        source.revision.runIdentity, std::make_shared<const Sample>(Sample{source.matter, source.revision.time, {}}),
        engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>{0}, world::SurfaceReference{});
    engine::camera::FlightState state{{}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 4};
    state.eyeMeters =
        world::subtractVectors({2, 2, 2.03125}, world::scaleVector(engine::camera::flightForward(state), 145.));
    for (const auto area :
         {engine::camera::FlightViewport{0, 0, 2880, 1800}, engine::camera::FlightViewport{0, 0, 3456, 2168}}) {
        const auto view = checked(engine::camera::projectFlight(state, source.revision, area));
        const auto ray = checked(engine::camera::pixelRay(view, area.widthPixels - 120, area.heightPixels / 2));
        const auto surface = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
        require(!surface.crossings.empty(), "missing 145 m test boundary");
        const auto index = engine::voxelGrid::voxelIndexAt(surface.crossings.front().positionMeters).value();
        const auto anchor = [](auto value) {
            constexpr auto side = engine::terrainDetail::surfaceEdgeVoxels;
            return value - (value % side + side) % side;
        };
        compareSurfaceLimit(graphics, snapshot, view,
                            engine::voxelGrid::VoxelIndex{anchor(index.coordinateX), anchor(index.coordinateY),
                                                          anchor(index.coordinateZ)});
    }
}
} // namespace derivean::application::test::flightTerrain
