#include "flight-terrain/FlightControls.hpp"
#include "planet-run/schema/PlanetModel.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-render/constant/FlightBudget.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
constexpr engine::camera::FlightViewport window{0, 0, 1440, 900};
constexpr double down = -std::numbers::pi / 2;

void outline(GraphicsDevice& graphics, const Coverage& coverage, const FlightView& view, const Image& image,
             bool horizon) {
    const auto width = view.viewport.widthPixels;
    const auto height = view.viewport.heightPixels;
    const double focal = height / (2 * view.tangentHalfVertical);
    const auto samples = readCoverage(graphics, view);
    double maximumPixels = 0, maximumMeters = 0;
    for (const int offset : {-96, -48, 0, 48, 96}) {
        const int column = static_cast<int>(width / 2) + offset;
        const auto crossing = [&](double row) {
            const auto ray = checked(engine::camera::cameraRay(view, (column + 0.5) / width, row / height));
            return checked(world::readSurfaceRay(coverage.source.matter, view.eyeMeters, ray.direction));
        };
        double low = 0, high = horizon ? height : height / 2.;
        require(crossing(low).crossings.empty() && !crossing(high).crossings.empty(), "missing S01 limb bracket");
        for (int iteration = 0; iteration < 26; ++iteration) {
            const double middle = std::midpoint(low, high);
            if (crossing(middle).crossings.empty()) {
                low = middle;
            } else {
                high = middle;
            }
        }
        unsigned first = 0;
        while (first < height && pixel(image, column, first) == Color{}) {
            ++first;
        }
        require(first < height && samples.at(first * width + column) > 0, "limb lacks GPU coverage");
        const auto edge = first + 1. - samples.at(first * width + column) / 16.;
        const double error = std::abs(edge - high);
        maximumPixels = std::max(maximumPixels, error);
        // Pixel offset in a plane perpendicular to the optical axis at the S01 crossing depth.
        const auto point = crossing(high).crossings.front().positionMeters;
        const auto depth = world::computeDotProduct(world::subtractVectors(point, view.eyeMeters), view.forward);
        maximumMeters = std::max(maximumMeters, error * depth / focal);
    }
    std::printf("[flight-terrain] seeded %s | 5 S01 columns | max edge %.6f px | transverse %.3f m\n",
                horizon ? "horizon" : "orbit", maximumPixels, maximumMeters);
    requireNear(maximumPixels, 0, 0.51, "seeded S01 limb vs GPU coverage");
}

void footprint(const Coverage& coverage, const FlightView& view, const Image& image) {
    const auto focal = view.viewport.heightPixels / (2 * view.tangentHalfVertical);
    const auto radius = static_cast<int>(std::ceil(4000 * focal / 8192.));
    const auto centerX = static_cast<int>(window.widthPixels / 2);
    const auto centerY = static_cast<int>(window.heightPixels / 2);
    require(radius < std::min(centerX, centerY), "8 km square outside the drawable");
    for (int row = centerY - radius; row < centerY + radius; ++row) {
        const auto* line = static_cast<const std::uint8_t*>(image->pixels) + row * image->pitch;
        for (int column = centerX - radius; column < centerX + radius; ++column) {
            const auto* color = line + 3 * column;
            require(color[0] || color[1] || color[2], "uncovered pixel inside the 64 square kilometre patch");
        }
    }
    for (const int horizontal : {-4000, 0, 4000}) {
        for (const int vertical : {-4000, 0, 4000}) {
            const auto ray =
                checked(engine::camera::cameraRay(view, 0.5 + horizontal * focal / (8192 * window.widthPixels),
                                                  0.5 + vertical * focal / (8192 * window.heightPixels)));
            const auto hit = checked(world::readSurfaceRay(coverage.source.matter, view.eyeMeters, ray.direction));
            require(!hit.crossings.empty(), "S01 footprint did not hit matter");
            requireNear(hit.crossings.front().distanceMeters, std::hypot(8192., horizontal, vertical),
                        std::ldexp(64., -29), "seeded patch S01 distance (m)");
        }
    }
    std::printf("[flight-terrain] 64 km² | 8192 m | %.3f deg | %ux%u | %d x %d pixels covered\n",
                360 * std::atan(view.tangentHalfVertical) / std::numbers::pi, window.widthPixels, window.heightPixels,
                2 * radius, 2 * radius);
}

void nearSeededSurface(GraphicsDevice& graphics, const Coverage& coverage, const FlightView& view,
                       const render::VoxelLighting& lighting, const Image& fallback) {
    namespace detail = engine::terrainDetail;
    const auto selection = checked(detail::selectDetail(coverage, view));
    require(!selection.surfaceTiles.empty() && !selection.surfaceTileBudgetExceeded,
            "seeded approach requested no native detail");
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    std::vector<render::FlightTile> tiles;
    tiles.reserve(selection.surfaceTiles.size());
    for (const auto lower : selection.surfaceTiles) {
        tiles.push_back(
            std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower))));
    }
    const auto built = Clock::now();
    const auto terrain =
        checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
    const auto prepared = Clock::now();
    double recorded = 0;
    const auto detailed = renderImage(graphics, view, *terrain, lighting, &recorded);
    const auto downloaded = Clock::now();
    const auto transfer = graphics.voxelTerrainResources().flight().transfer();
    require(transfer.uploadedPages && transfer.uploadedBytes > 0, "missing seeded device detail");
    require(transfer.uploadedBytes <= transfer.residentBytes && transfer.residentBytes <= transfer.chargedBytes &&
                transfer.chargedBytes <= render::flightBudgetBytes,
            "seeded 8 m payload or queued retirements exceed the flight budget");
    double repeated = 0;
    requireSameImage(detailed, renderImage(graphics, view, *terrain, lighting, &repeated));
    require(!graphics.voxelTerrainResources().flight().transfer().uploadedBytes,
            "stationary eye reuploaded seeded pages");
    std::size_t changed = 0;
    for (unsigned row = 0; row < view.viewport.heightPixels; ++row) {
        for (unsigned column = 0; column < view.viewport.widthPixels; ++column) {
            const auto prior = pixel(fallback, column, row);
            const auto after = pixel(detailed, column, row);
            require(prior != Color{} && after != Color{}, "empty seeded terrain during the 8 m approach");
            changed += prior != after;
        }
    }
    const auto nativePixels = nativePixelCount(graphics, view);
    std::printf("[flight-terrain] seeded 8 m | native D32 %zu pixels | charged %zu B of %zu B\n", nativePixels,
                transfer.chargedBytes, render::flightBudgetBytes);
    require(nativePixels > 0, "seeded 8 m approach produced no native depth");
    require(changed > 0, "seeded 8 m approach never displayed native detail over the fallback");
    saveImage(detailed, "flight-seed-eight", graphics);
    std::printf("[flight-terrain] seeded 8 m | %zu tiles %zu pages | build %.3f pack %.3f record %.3f readback total "
                "%.3f repeat %.3f ms | uploaded %zu B resident %zu B | %zu pixels differ from fallback\n",
                tiles.size(), transfer.uploadedPages, std::chrono::duration<double, std::milli>(built - start).count(),
                std::chrono::duration<double, std::milli>(prepared - built).count(), recorded,
                std::chrono::duration<double, std::milli>(downloaded - prepared).count(), repeated,
                transfer.uploadedBytes, transfer.residentBytes, changed);
}
} // namespace

void checkPlanet(GraphicsDevice& graphics) {
    engine::WorkQueue queue(2);
    const auto snapshot = checked(engine::planetRun::PlanetModel::initialize({42, 1, 8, 0}, 517, {}, queue));
    const auto coverage = checked(buildCoverage(engine::voxelStream::sourceFrom(snapshot).value()));
    const auto& triangle = coverage.regions.front()->triangles.front();
    const auto& corners = triangle.cornersMeters;
    const auto right = world::normalizeVector(world::subtractVectors(corners[1], corners[0]));
    const auto center =
        world::scaleVector(world::addVectors(world::addVectors(corners[0], corners[1]), corners[2]), 1. / 3);
    const render::VoxelLighting illumination{220000, triangle.outward};
    std::shared_ptr<const render::FlightTerrain> terrain;
    const auto draw = [&](double altitude, double pitch) {
        const auto eye = world::addVectors(center, world::scaleVector(triangle.outward, altitude));
        const auto view = checked(
            engine::camera::projectFlight({eye, right, triangle.outward, pitch}, coverage.source.revision, window));
        const auto selection = checked(engine::terrainDetail::selectDetail(coverage, view));
        terrain = checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, terrain.get()));
        auto image = renderImage(graphics, view, *terrain, illumination);
        return std::pair(view, std::move(image));
    };
    std::printf("[flight-terrain] seed 42 refinement 1 step 0/8 revision %llu | point %u | center %.9f %.9f %.9f m\n",
                static_cast<unsigned long long>(coverage.source.revision.revision), triangle.point, center.coordinateX,
                center.coordinateY, center.coordinateZ);
    const auto [orbit, orbitalImage] = draw(16'000'000, down);
    saveImage(orbitalImage, "flight-seed-orbit", graphics);
    outline(graphics, coverage, orbit, orbitalImage, false);
    const auto [mountain, footprintImage] = draw(8192, down);
    footprint(coverage, mountain, footprintImage);
    const auto [level, horizonImage] = draw(8192, 0);
    saveImage(horizonImage, "flight-seed-horizon", graphics);
    outline(graphics, coverage, level, horizonImage, true);
    for (const double altitude : {1024., 128., 16., 8., 1.5, 16., 128., 1024.}) {
        const auto [view, surface] = draw(altitude, down);
        const auto hit = checked(world::readSurfaceRay(coverage.source.matter, view.eyeMeters, view.forward));
        require(!hit.crossings.empty() && hit.crossings.front().point == triangle.point, "lost the seeded S01 patch");
        requireNear(hit.crossings.front().distanceMeters, altitude, std::ldexp(64., -29), "S01 stand-off (m)");
        require(pixel(surface, window.widthPixels / 2, window.heightPixels / 2) != Color{}, "empty descent fallback");
        if (altitude == 8.) {
            nearSeededSurface(graphics, coverage, view, illumination, surface);
        }
    }
    requireSameImage(orbitalImage, draw(16'000'000, down).second);
    checkFlightSky(graphics, coverage, snapshot);
}
} // namespace derivean::application::test::flightTerrain
