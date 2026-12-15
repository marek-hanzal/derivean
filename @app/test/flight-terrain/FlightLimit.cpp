#include "flight-terrain/FlightLimit.hpp"
#include "camera/fn/FlightMotion.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-stream/service/TerrainStream.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/FlightPass.hpp"
#include <algorithm>
#include <cstdio>
#include <format>
#include <numbers>
#include <thread>

namespace derivean::application::test::flightTerrain {
namespace {
namespace streaming = engine::terrainStream;
using Clock = std::chrono::steady_clock;

std::shared_ptr<const streaming::TerrainFrame> settled(streaming::TerrainStream& stream,
                                                       const streaming::TerrainStream::Snapshot& snapshot,
                                                       const FlightView& view) {
    auto result = stream.request(snapshot, view);
    require(result.has_value(), result ? "" : result.error());
    const auto deadline = Clock::now() + std::chrono::seconds(30);
    while (true) {
        const auto status = stream.read();
        require(status.error.empty(), status.error);
        if (!status.pending && status.frame && status.frame->snapshot == snapshot && status.frame->view == view) {
            return status.frame;
        }
        require(Clock::now() < deadline, "timed out waiting for the surface limit");
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
}

struct Difference {
    unsigned changed = 0;
    unsigned coverage = 0;
    int peak = 0;
    int left = 0;
    int top = 0;
    int right = 0;
    int bottom = 0;
    double sum = 0;
};

Difference compare(const Image& actual, const Image& reference, const FlightView& view) {
    const auto area = render::flightViewport(view, actual->w, actual->h);
    require(area && actual->w == reference->w && actual->h == reference->h, "invalid flight comparison viewport");
    const auto black = [](const std::uint8_t* color) {
        return !color[0] && !color[1] && !color[2];
    };
    Difference result{};
    result.left = actual->w;
    result.top = actual->h;
    for (int row = area->y; row < area->y + area->h; ++row) {
        const auto* first = static_cast<const std::uint8_t*>(actual->pixels) + row * actual->pitch;
        const auto* second = static_cast<const std::uint8_t*>(reference->pixels) + row * reference->pitch;
        for (int column = area->x; column < area->x + area->w; ++column) {
            const auto* original = first + column * 3;
            const auto* replacement = second + column * 3;
            if (original[0] == replacement[0] && original[1] == replacement[1] && original[2] == replacement[2]) {
                continue;
            }
            ++result.changed;
            result.left = std::min(column, result.left);
            result.right = std::max(column, result.right);
            result.top = std::min(row, result.top);
            result.bottom = std::max(row, result.bottom);
            result.coverage += black(original) != black(replacement);
            for (int channel = 0; channel < 3; ++channel) {
                const int difference = std::abs(original[channel] - replacement[channel]);
                result.peak = std::max(result.peak, difference);
                result.sum += difference / 3.;
            }
        }
    }
    return result;
}
} // namespace

void compareSurfaceLimit(GraphicsDevice& graphics, const streaming::TerrainStream::Snapshot& snapshot,
                         const FlightView& view, std::optional<engine::voxelGrid::VoxelIndex> target) {
    streaming::TerrainStream stream;
    const auto frame = settled(stream, snapshot, view);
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
    const auto tile = std::make_shared<const engine::terrainDetail::SurfaceTile>(
        checked(engine::terrainDetail::buildSurfaceTile(coverage, *missing)));
    const auto displayed = checked(
        render::prepareFlightTerrain(coverage, frame->visibleRegions, frame->nativeFrame.get(), nullptr, tiles));
    tiles.push_back(tile);
    const auto reference = checked(render::prepareFlightTerrain(coverage, frame->visibleRegions,
                                                                frame->nativeFrame.get(), displayed.get(), tiles));
    const auto stellar = checked(engine::planetaryLight::evaluate(view.revision)).light;
    const render::VoxelLighting illumination{
        stellar.irradianceWattsPerSquareMeter, stellar.towardStar, 100000, stellar.distanceMeters, false,
        render::stellarReflectionExposure};
    const auto [first, second, third] = *missing;
    const auto rank = std::distance(selection.surfaceTiles.begin(), missing) + 1;
    std::printf(
        "[flight-limit] %ux%u | %s rank %td admitted %zu/%zu (%lld,%lld,%lld) | %zu faces + %zu | stellar %.6f W/m2\n",
        view.viewport.widthPixels, view.viewport.heightPixels, target ? "incline" : "horizon", rank, admitted,
        frame->surface->tiles.size(), static_cast<long long>(first), static_cast<long long>(second),
        static_cast<long long>(third), frame->surface->faceCount, tile->faceCount,
        stellar.irradianceWattsPerSquareMeter);
    // Compare the same committed sample with and without this one tile. For an
    // admitted tile the detailed image is the production frame, otherwise the coarse one is.
    // Horizon differences, timings and exact RGB magnitudes are profiling data.
    bool saved = false;
    for (const double offset : {0., 0.03125, 0.0625, 0.125, 0.0625, 0.03125, 0.}) {
        auto shifted = view;
        shifted.eyeMeters = world::addVectors(view.eyeMeters, world::scaleVector(view.right, offset));
        const auto actual = renderImage(graphics, shifted, *displayed, illumination);
        const auto detailed = renderImage(graphics, shifted, *reference, illumination);
        const auto change = compare(actual, detailed, shifted);
        const auto width = static_cast<unsigned>(std::max(0, change.right - change.left + 1));
        const auto height = static_cast<unsigned>(std::max(0, change.bottom - change.top + 1));
        std::printf("[flight-limit] offset %.5f m | %u changed, %u coverage | peak %d mean absolute %.4f RGB8 | "
                    "rectangle %d %d %ux%u\n",
                    offset, change.changed, change.coverage, change.peak, change.sum / std::max(1U, width * height),
                    change.left, change.top, width, height);
        if (!saved) {
            if (target) {
                require(change.changed > 0, "the 145 m control tile made no visible difference");
                auto crop = shifted;
                crop.viewport = {static_cast<unsigned>(change.left), static_cast<unsigned>(change.top), width, height};
                require(compare(actual, detailed, crop).changed == change.changed,
                        "offset flight viewport missed changes inside the measured rectangle");
            }
            saved = true;
            const auto label = std::format("flight-limit-{}-{}x{}", target ? "incline" : "horizon",
                                           view.viewport.widthPixels, view.viewport.heightPixels);
            saveImage(actual, label + "-without", graphics);
            saveImage(detailed, label + "-with", graphics);
        }
    }
    std::fflush(stdout);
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
