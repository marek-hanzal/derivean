#include "flight-terrain/FlightControls.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-render/fn/DrawFlightVoxels.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
namespace grid = engine::voxelGrid;
namespace detail = engine::terrainDetail;
namespace streaming = engine::voxelStream;
namespace collision = engine::voxelCollision;
constexpr render::VoxelLighting fromAbove{200000, {0, 0, 1}};

Coverage plane() {
    const auto vertex = [](double horizontal, double depth) {
        return Vector3Double{horizontal, depth, 2.03125 + 0.375 * (horizontal - 2) - 0.25 * (depth - 2)};
    };
    const world::MaterialVolume support{{vertex(-16, -16), vertex(32, -16), vertex(-16, 32), Vector3Double{2, 2, -62}}};
    return checked(buildCoverage(makeSource({engine::test::voxelControl::uniformMatter(support, 0)}, 1)));
}

void compareTile(GraphicsDevice& graphics, const Coverage& coverage, const render::FlightTile& tile,
                 const std::shared_ptr<const render::VoxelTerrain>& reference, double edgePixels) {
    auto view = checked(engine::camera::projectFlight({{2, 2, 10}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                      coverage.source.revision, drawable));
    const auto focal = drawable.heightPixels / (2 * view.tangentHalfVertical);
    const auto distance = grid::VoxelEdgeMeters * focal / edgePixels;
    view.eyeMeters.coordinateZ = 2 + distance;
    view.originMeters.coordinateZ = std::floor(view.eyeMeters.coordinateZ);
    const auto selection = checked(detail::selectDetail(coverage, view));
    require(std::ranges::contains(selection.surfaceTiles, tile->box.lower), "missing resolvable surface tile");
    const std::array tiles{tile};
    const auto terrain =
        checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
    const auto again =
        checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, terrain.get(), tiles));
    require(terrain->pages.size() == 1 && terrain->pages[0].appearance == again->pages[0].appearance &&
                terrain->pages[0].appearance->faces.size() == reference->faces.size(),
            "tile did not retain the S09b face set");
    const auto actual = renderImage(graphics, view, *terrain, fromAbove);
    requireSameImage(actual, renderImage(graphics, view, *again, fromAbove));
    const auto transfer = graphics.voxelTerrainResources().flight().transfer();
    require(transfer.reusedPages == 1 && transfer.uploadedBytes == 0, "stationary tile reuploaded");
    const auto expected = readGpuImage(graphics, actual->w, actual->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        return render::drawFlightVoxels(graphics, commands, target, actual->w, actual->h, view, reference, fromAbove);
    });
    const auto fallback = renderImage(graphics, view, *prepare(coverage), fromAbove);
    int matched = 0;
    int changed = 0;
    int worst = 0;
    for (unsigned row = 0; row < drawable.heightPixels; ++row) {
        for (unsigned column = 0; column < drawable.widthPixels; ++column) {
            const int horizontal = column + drawable.leftPixels;
            const int vertical = row + drawable.topPixels;
            const auto native = pixel(expected, horizontal, vertical);
            const auto composite = pixel(actual, horizontal, vertical);
            const auto underlying = pixel(fallback, horizontal, vertical);
            if (native != Color{}) {
                ++matched;
                changed += native != underlying;
                for (std::size_t channel = 0; channel < 3; ++channel) {
                    worst = std::max(worst, std::abs(native[channel] - composite[channel]));
                }
            } else {
                requireSameColor(composite, underlying, 0, "uncovered tile perimeter");
            }
        }
    }
    std::printf("[flight-terrain] native tile | distance %.4f m | %.2f px/edge | %d native pixels | %d distinct from "
                "exterior | worst RGB %d\n",
                distance, edgePixels, matched, changed, worst);
    require(matched > 900 && changed > 500 && worst <= 1, "surface tile differs from independent native draw");
    if (edgePixels == 2) {
        saveImage(actual, "flight-tile-two-pixels", graphics);
    }
}
} // namespace

void checkSurfaceTiles(GraphicsDevice& graphics) {
    const auto coverage = plane();
    const auto tile = std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, {})));
    require(tile->singlePlane, "expected certified single plane");
    const auto geometry = checked(grid::buildGeometry(coverage.source.matter, tile->box));
    const std::array regions{geometry};
    const auto reference = checked(render::prepareVoxelTerrain(regions, *coverage.source.material));
    for (const double pixels : {1., 2., 4., 2., 1.}) {
        compareTile(graphics, coverage, tile, reference, pixels);
    }
    streaming::Frame frame{};
    frame.source = coverage.source;
    auto product = std::make_shared<streaming::RegionProduct>();
    product->geometry = geometry;
    frame.regions.push_back({{}, streaming::RegionStatus::ready, product, {}});
    frame.collision = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, {}));
    const auto overlap = checked(render::prepareFlightTerrain(coverage, {}, &frame, nullptr, std::array{tile}));
    const auto freshView = checked(render::prepareFlightTerrain(coverage, {}, &frame, overlap.get(), std::array{tile}));
    require(freshView->native == overlap->native && freshView->pages[0].appearance == overlap->pages[0].appearance,
            "a camera change rebuilt identical native geometry and exposure");
    require(overlap->native->faces.size() == reference->faces.size() && overlap->pages[0].appearance->faces.empty(),
            "a tile and a collision region submitted the same native faces twice");
}
} // namespace derivean::application::test::flightTerrain
