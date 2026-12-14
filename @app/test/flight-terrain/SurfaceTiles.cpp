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

Coverage plane(unsigned revision = 1, double temperatureKelvin = 1800, const Coverage* previous = nullptr) {
    const auto vertex = [](double horizontal, double depth) {
        return Vector3Double{horizontal, depth, 2.03125 + 0.375 * (horizontal - 2) - 0.25 * (depth - 2)};
    };
    const world::MaterialVolume support{{vertex(-16, -16), vertex(32, -16), vertex(-16, 32), Vector3Double{2, 2, -62}}};
    return checked(buildCoverage(
        makeSource({engine::test::voxelControl::uniformMatter(support, 0)}, revision, temperatureKelvin), previous));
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
    const auto exterior = prepare(coverage);
    const auto fallback = renderImage(graphics, view, *exterior, fromAbove);
    // Hold coverage, pose and S04 fixed. With reflection disabled every covered sample on this
    // homogeneous tetrahedron must encode precisely the same emission at both resolutions.
    const render::VoxelLighting dark{0, {0, 0, 1}, 10000};
    const auto emitted = renderImage(graphics, view, *exterior, dark);
    requireSameImage(emitted, renderImage(graphics, view, *terrain, dark));
    int matched = 0;
    int changed = 0;
    int worst = 0;
    int sampleCount = 0;
    std::array<double, 3> difference{};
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
                // The inner 16 x 16 voxels exclude the tile boundary and sample the same inclined plane.
                if (std::abs(static_cast<int>(column) + 0.5 - drawable.widthPixels / 2.) < 8 * edgePixels &&
                    std::abs(static_cast<int>(row) + 0.5 - drawable.heightPixels / 2.) < 8 * edgePixels) {
                    ++sampleCount;
                    for (std::size_t channel = 0; channel < 3; ++channel) {
                        difference[channel] += native[channel] - underlying[channel];
                    }
                }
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
    require(matched > 900 && changed > 0 && worst <= 1 && sampleCount > 0,
            "surface tile differs from independent native draw");
    const auto bias =
        std::max({std::abs(difference[0]), std::abs(difference[1]), std::abs(difference[2])}) / sampleCount;
    std::printf("[flight-terrain] native vs exterior | central area %d pixels | peak mean RGB8 bias %.3f\n",
                sampleCount, bias);
    if (edgePixels == 2) {
        saveImage(actual, "flight-tile-two-pixels", graphics);
    }
    requireNear(bias, 0, 5, "mean RGB8 bias over a 16 voxel patch");
}

FlightView overhead(const Coverage& coverage) {
    return checked(engine::camera::projectFlight({{2, 2, 18}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2},
                                                 coverage.source.revision, drawable));
}

void checkRebinding(GraphicsDevice& graphics, const Coverage& initial, const render::FlightTile& tile) {
    const auto unchanged = plane(2, 1800, &initial);
    const auto heated = plane(3, 2700, &unchanged);
    const render::VoxelLighting dark{0, {0, 0, 1}, 10000};
    std::shared_ptr<const render::FlightTerrain> terrain;
    const auto draw = [&](const Coverage& coverage) {
        const auto view = overhead(coverage);
        const auto selection = checked(detail::selectDetail(coverage, view));
        auto current = std::make_shared<detail::SurfaceTile>(*tile);
        current->source = coverage.source;
        const std::array<render::FlightTile, 1> tiles{std::move(current)};
        terrain =
            checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, terrain.get(), tiles));
        return renderImage(graphics, view, *terrain, dark);
    };
    const auto first = draw(initial);
    require(!render::prepareFlightTerrain(unchanged, {}, nullptr, terrain.get(), std::array{tile}),
            "accepted a prior thermal column on a new surface");
    requireSameImage(first, draw(unchanged));
    const auto retained = graphics.voxelTerrainResources().flight().transfer();
    const auto changed = draw(heated);
    const auto updated = graphics.voxelTerrainResources().flight().transfer();
    const int column = drawable.leftPixels + drawable.widthPixels / 2;
    const int row = drawable.topPixels + drawable.heightPixels / 2;
    const auto cold = pixel(first, column, row);
    const auto hot = pixel(changed, column, row);
    std::printf("[flight-terrain] tile rebind | identical %zu B | heated %zu B | central red %d -> %d\n",
                retained.uploadedBytes, updated.uploadedBytes, cold[0], hot[0]);
    require(hot[0] > cold[0] && updated.uploadedPages == 1 && updated.uploadedRegions > 0,
            "stationary eye did not see the current thermal column");
    require(retained.reusedPages == 1 && retained.uploadedBytes == 0,
            "a rebound tile with identical geometry and material was uploaded again");
}
} // namespace

void checkPageCorner(GraphicsDevice& graphics) {
    // At 8 m the three eye coordinates are just below opposite half-ULPs. The upper corner
    // projects to x + 1719.41, z = 0.01563514 m. A 0.13 px shift crosses a sample centre.
    ControlPoints points;
    addBox(points, {7.875, 7.875, 7.875}, {8, 8, 8});
    const auto coverage = checked(buildCoverage(makeSource(points, 1)));
    const grid::VoxelIndex lower{32, 32, 32};
    const auto tile = std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower)));
    const auto terrain = checked(render::prepareFlightTerrain(coverage, {}, nullptr, nullptr, std::array{tile}));
    require(terrain->pages.front().appearance->faces.size() == 6, "missing native page corner");
    const auto geometry = checked(grid::buildGeometry(coverage.source.matter, {{63, 63, 63}, {64, 64, 64}}));
    const auto reference = checked(render::prepareVoxelTerrain(std::array{geometry}, *coverage.source.material));
    auto view = side(coverage, {8.008818148612976, 8.008818148612976, 8.0176348695755});
    view.viewport = {0, 0, 3456, 2168};
    view.forward = {-0.6938550012475744, -0.6938550012475744, -0.19269269443198223};
    view.right = {0.13625431091796192, 0.13625431091796192, -0.9812591530847206};
    view.up = world::computeCrossProduct(view.right, view.forward);
    const auto position = engine::camera::clipPosition(view, {8, 8, 8}).value();
    requireNear(position.coordinateX * 1728, 1719.41, 1e-6, "page corner projection (px)");
    const auto page = renderImage(graphics, view, *terrain, fromAbove);
    const auto native = readGpuImage(graphics, page->w, page->h, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
        return render::drawFlightVoxels(graphics, commands, target, page->w, page->h, view, reference, fromAbove);
    });
    unsigned changed = 0;
    int maximum = 0;
    for (int row = 0; row < page->h; ++row) {
        const auto* first = static_cast<const std::uint8_t*>(page->pixels) + row * page->pitch;
        const auto* second = static_cast<const std::uint8_t*>(native->pixels) + row * native->pitch;
        for (int column = 0; column < page->w * 3; column += 3) {
            changed += first[column] != second[column];
            maximum = std::max(maximum, std::abs(first[column] - second[column]));
        }
    }
    std::printf("[flight-terrain] page corner 3456x2168 | changed red %u | max %d\n", changed, maximum);
    requireSameImage(native, page);
}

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
    const auto view = overhead(coverage);
    const auto native = renderImage(graphics, view, *overlap, fromAbove);
    require(graphics.voxelTerrainResources().flight().transfer().uploadedPages == 1,
            "full native overlap issued an extra device page");
    requireSameImage(native, renderImage(graphics, view, *freshView, fromAbove));
    require(graphics.voxelTerrainResources().flight().transfer().uploadedBytes == 0, "native overlap reuploaded");
    auto half = tile->box;
    half.upper.coordinateX = detail::surfaceEdgeVoxels / 2;
    auto partialProduct = std::make_shared<streaming::RegionProduct>();
    partialProduct->geometry = checked(grid::buildGeometry(coverage.source.matter, half));
    frame.regions.front().product = partialProduct;
    const std::array partialRegions{partialProduct->geometry};
    frame.collision = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), partialRegions, {}));
    const auto split = checked(render::prepareFlightTerrain(coverage, {}, &frame, freshView.get(), std::array{tile}));
    require(!split->native->faces.empty() && !split->pages.front().appearance->faces.empty() &&
                split->native->faces.size() + split->pages.front().appearance->faces.size() == reference->faces.size(),
            "partial overlap duplicated or dropped a face");
    requireSameImage(native, renderImage(graphics, view, *split, fromAbove));
    auto exposed = fromAbove;
    exposed.irradianceWattsPerSquareMeter /= 256;
    exposed.reflectionExposure = 256;
    requireSameImage(native, renderImage(graphics, view, *split, exposed));
    exposed.occluded = true;
    const auto shaded = renderImage(graphics, view, *split, exposed);
    const auto emitted = renderImage(graphics, view, *split, {});
    const int center = drawable.leftPixels + drawable.widthPixels / 2;
    const int middle = drawable.topPixels + drawable.heightPixels / 2;
    require(pixel(shaded, center - 12, middle) == pixel(emitted, center - 12, middle) &&
                pixel(shaded, center - 12, middle) != pixel(native, center - 12, middle),
            "occluded native group lost emission or reflected direct light");
    require(pixel(shaded, center + 12, middle) == pixel(native, center + 12, middle) &&
                pixel(shaded, center + 12, middle) != pixel(emitted, center + 12, middle),
            "receiver occlusion affected a neighbouring surface page");
    const auto exterior = prepare(coverage);
    requireSameImage(renderImage(graphics, view, *exterior, fromAbove),
                     renderImage(graphics, view, *exterior, exposed));
    std::printf("[flight-terrain] native overlap | full %zu + 0 faces | half %zu + %zu | same image\n",
                overlap->native->faces.size(), split->native->faces.size(),
                split->pages.front().appearance->faces.size());
    checkRebinding(graphics, coverage, tile);
}
} // namespace derivean::application::test::flightTerrain
