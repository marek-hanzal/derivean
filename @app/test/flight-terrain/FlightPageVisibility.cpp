#include "flight-terrain/FlightControls.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-render/fn/VoxelFaceStorage.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
namespace material = engine::test::voxelControl;
namespace grid = engine::voxelGrid;
namespace detail = engine::terrainDetail;

engine::voxelStream::Source makeSlabs() {
    ControlPoints front, rear;
    addBox(front, {0.046875, 1.5, 0}, {0.75, 1.75, 0.5});
    addBox(rear, {0.046875, 4.125, 0}, {0.75, 4.5, 0.5});
    auto source = makeSource(front, 1, 1800);
    material::assignIron(front, 1800);
    material::assignIron(rear, 2700);
    front.append_range(rear);
    source.matter = checked(world::makeMatterView(front, 1, source.matter->layout));
    source.material = material::ironColumn(source.matter);
    return source;
}

engine::voxelStream::Source makeSlope() {
    const world::MaterialVolume support{{Vector3Double{-0.1787109375, 1, -2}, Vector3Double{1.5166015625, 8, 0},
                                         Vector3Double{-0.1787109375, 1, 2}, Vector3Double{3.8212890625, 1, 0}}};
    return makeSource({material::uniformMatter(support, 0)}, 1, 1800);
}

void checkPage(GraphicsDevice& graphics, bool oblique) {
    const auto source = oblique ? makeSlope() : makeSlabs();
    const auto coverage = checked(buildCoverage(source));
    const auto eye = oblique ? Vector3Double{-0.015625, 1.75, 0.0625} : Vector3Double{0.015625, 1.25, 0.0625};
    const auto right = oblique ? Vector3Double{4 / std::sqrt(17.), -1 / std::sqrt(17.), 0} : Vector3Double{1, 0, 0};
    const auto view =
        checked(engine::camera::projectFlight({eye, right, {0, 0, 1}, 0, 1}, source.revision, {0, 0, 513, 321}));
    const auto ray = checked(engine::camera::pixelRay(view, 256, 160));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    require(oblique == !physical.crossings.empty(), "unexpected page visibility reference");
    if (oblique) {
        requireNear(physical.crossings.front().positionMeters.coordinateY, 4.125, 1e-10, "oblique S01 entry (m)");
    }
    // The Jolt window starts at Y=2 m, so the first wall must come from the displayed tile.
    const auto frame = nativeFrame(source, {{-1, 16, -1}, {8, 40, 5}});
    const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, 4));
    const auto raw = frame.collision->castRay(ray.originMeters, end);
    const auto expected = oblique ? grid::VoxelIndex{1, 18, 0} : grid::VoxelIndex{0, 33, 0};
    require(raw.contact && raw.contact->voxel == expected, "missing rear Jolt contact");
    const auto tile = std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, {})));
    std::vector<std::size_t> indices(coverage.regions.size());
    std::iota(indices.begin(), indices.end(), 0);
    const auto terrain = checked(render::prepareFlightTerrain(coverage, indices, &frame, nullptr, std::array{tile}));
    require(terrain->pages.size() == 1 && !terrain->pages.front().appearance->pageFaces.empty(),
            "expected a compact front page");
    const render::VoxelLighting emission{0, {0, -1, 0}, 10000};
    const auto standalone = [&](const auto& reference) {
        const auto native = checked(render::prepareFlightTerrain(coverage, {}, &reference));
        static_cast<void>(renderImage(graphics, view, *native, emission));
        return readNativeDistance(graphics, view, 256, 160);
    };
    const auto nearby = nativeFrame(source, {{-1, 8, -1}, {8, 16, 5}});
    const auto standaloneFront = standalone(nearby);
    const auto standaloneRear = standalone(frame);
    const auto rear = renderImage(graphics, view, *prepare(coverage, &frame), emission);
    const auto behind = readNativeDistance(graphics, view, 256, 160);
    const auto packed = renderImage(graphics, view, *terrain, emission);
    const auto visible = readNativeDistance(graphics, view, 256, 160);
    auto expanded = *terrain;
    auto page = std::make_shared<render::VoxelTerrain>(*terrain->pages.front().appearance);
    for (std::size_t index = 0; index < page->pageFaces.size(); ++index) {
        page->faces.push_back(render::voxelFaceAt(*page, index));
    }
    page->pageFaces.clear();
    expanded.pages.front().appearance = std::move(page);
    const auto full = renderImage(graphics, view, expanded, emission);
    const auto distance = readNativeDistance(graphics, view, 256, 160);
    std::printf("[flight-terrain] page in front of Jolt | S01 %zu crossings, Jolt %.8f m, without page %.8f m, compact "
                "%.8f m, full %.8f m | red %d -> %d\n",
                physical.crossings.size(), raw.contact->distanceMeters, behind, visible, distance,
                pixel(rear, 256, 160)[0], pixel(packed, 256, 160)[0]);
    if (oblique) {
        requireNear(raw.contact->distanceMeters, (9 * std::sqrt(17.) - 1) / 64., 1e-6, "rear Jolt distance (m)");
        require(behind > visible && visible > 0, "missing oblique wall in D32");
        const auto rearError = wallErrorPixels(view, ray, behind, &Vector3Double::coordinateX, 0.125);
        const auto pageError = wallErrorPixels(view, ray, visible, &Vector3Double::coordinateX, 0);
        std::printf("[flight-terrain] oblique wall error rear %.6f px, front %.6f px\n", rearError, pageError);
        require(rearError < 1. / 256 && pageError < 1. / 256, "oblique depth differs from the native wall");
    } else {
        requireNear(behind, raw.contact->distanceMeters, 1e-6, "unobstructed rear native wall (m)");
        requireNear(visible, 0.234375, 1e-6, "foreground display page (m)");
    }
    requireNear(distance, visible, 0, "compact versus full native depth (m)");
    requireNear(behind, standaloneRear, 0, "unobstructed versus standalone rear wall (m)");
    requireNear(visible, standaloneFront, 0, "page versus standalone front wall (m)");
    requireSameImage(packed, full);
    if (!oblique) {
        require(pixel(packed, 256, 160)[0] < pixel(rear, 256, 160)[0], "hot rear slab bled through the front page");
    }
}
} // namespace

void checkPageVisibility(GraphicsDevice& graphics) {
    checkPage(graphics, false);
    checkPage(graphics, true);
}
} // namespace derivean::application::test::flightTerrain
