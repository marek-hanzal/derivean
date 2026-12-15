// 327 lines keep the shared CPU and GPU controls for subpixel coverage and its publication history together.
#pragma once
#include "flight-coverage/fn/PlanFlightCoverage.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-material/constant/VoxelAppearance.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::application::test::flightTerrain {
namespace subpixel {
using Source = engine::voxelStream::Source;
inline constexpr int middle = drawable.widthPixels / 2;
inline constexpr int row = drawable.heightPixels / 2 - 1;

inline Source controlSource(const ControlPoints& points, unsigned revision,
                            world::SpatialLayout layout = {{{-1024, 0, -1024}, {1024, 9216, 1024}}, 1024, 256}) {
    const auto matter = checked(world::makeMatterView(points, revision, layout));
    return {{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
            matter,
            engine::test::voxelControl::ironColumn(matter)};
}

inline Source scene(unsigned revision, std::optional<double> centerPixels, bool withPage = false) {
    // At focal length 256 px the near face of this 19.2 m cube covers 0.6 x 0.6 px.
    // The colder slab spans [0.4,1.6] px at its near face. Both are solid S01 volumes.
    ControlPoints points;
    const double offset = withPage ? 1 : 0;
    if (withPage) {
        addBox(points, {1.5, 3, 1}, {2, 7, 1.5});
    }
    addBox(points, {6.4 + offset, 4096 + offset, -16 + offset}, {25.6 + offset, 4100 + offset, 32 + offset});
    engine::test::voxelControl::assignIron(points, 1800);
    if (centerPixels) {
        ControlPoints cube;
        const double centerMeters = *centerPixels * 32 + offset;
        addBox(cube, {centerMeters - 9.6, 8192 + offset, 6.4 + offset},
               {centerMeters + 9.6, 8211.2 + offset, 25.6 + offset});
        engine::test::voxelControl::assignIron(cube, 2700);
        points.append_range(cube);
    }
    return controlSource(points, revision);
}

inline constexpr render::VoxelLighting emissionOnly{0, {0, -1, 0}, 10000};

// Linear sRGB relative luminance, IEC 61966-2-1 and BT.709 (docs/credits.md).
inline double luminance(double red, double green, double blue) {
    return 0.2126 * red + 0.7152 * green + 0.0722 * blue;
}

inline double fullPixel(const simulation::thermodynamics::ThermodynamicState& state) {
    // Pure iron, no reflection. Apply the documented peak response before area integration.
    const auto& phases = state.components.at(0);
    const auto iron =
        std::ranges::find(render::voxelAppearances, phases.component, &render::VoxelComponentAppearance::component);
    require(iron != render::voxelAppearances.end(), "missing subpixel iron profile");
    const double liquid =
        phases.liquidVolumeCubicMeters / (phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters);
    const double emissivity = std::lerp(iron->solid.emissivity, iron->liquid.emissivity, liquid);
    const auto radiation = simulation::material::blackbodyRadiance(state.temperatureKelvin);
    require(radiation.has_value(), "invalid subpixel thermal control");
    const double red = std::max(0., radiation->redChannel * emissivity);
    const double green = std::max(0., radiation->greenChannel * emissivity);
    const double blue = std::max(0., radiation->blueChannel * emissivity);
    return luminance(red, green, blue) /
           (emissionOnly.halfResponseWattsPerSquareMeterSteradian + std::max({red, green, blue}));
}

inline double decodedLuminance(Color color) {
    const auto linear = [](int code) {
        const double channel = code / 255.;
        return channel <= 0.04045 ? channel / 12.92 : std::pow((channel + 0.055) / 1.055, 2.4);
    };
    return luminance(linear(color[0]), linear(color[1]), linear(color[2]));
}

template <typename Observe> void checkNarrowFront(double slope, const Observe& observe) {
    // At 32 m/px the broad plate has thin projected sides. The separate 64 x 0.6 px
    // front can vanish between centre rays. Six draws for the front and two for its occluder.
    render::FlightCoverageBudget budget{};
    budget.maximumRegionDraws = 8;
    render::FlightCoveragePlan previous{};
    for (unsigned phase = 0; phase <= 4; ++phase) {
        ControlPoints points;
        const double height = -768. + phase * 8.;
        addBox(points, {-1024, 8192, height - 9.6}, {1024, 8192.125, height + 9.6});
        for (auto& point : points) {
            for (auto& corner : point.extent.cornersMeters) {
                corner.coordinateZ += slope * corner.coordinateX;
            }
        }
        // This disconnected broad plate shares a region buffer with the front.
        addBox(points, {-1024, 8192, -320}, {1024, 8208, -64});
        engine::test::voxelControl::assignIron(points, 2700);
        ControlPoints foreground;
        addBox(foreground, {-64, 4096, -480}, {64, 4100, -272});
        engine::test::voxelControl::assignIron(foreground, 1800);
        points.append_range(foreground);
        const world::SpatialLayout layout{{{-4096, 0, -2048}, {4096, 9216, 2048}}, 1024, 4096};
        const auto revision = phase + 1;
        const auto coverage = checked(buildCoverage(controlSource(points, revision, layout)));
        const auto& matter = coverage.source.matter;
        auto view = side(coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto terrain = prepare(coverage);
        require(terrain->regions.size() == 2, "front and broad plate must share a region behind a separate screen");
        auto plan = checked(render::planFlightCoverage(view, *terrain, budget, &previous));
        require(plan.budgetExceeded && plan.regionDraws <= budget.maximumRegionDraws,
                "narrow front needs atlas pressure");
        require(plan == checked(render::planFlightCoverage(view, *terrain, budget, &plan)),
                "paused narrow front changed");
        for (const int offset : {-24, 0, 24}) {
            const unsigned column = drawable.widthPixels / 2 + offset;
            const double center = drawable.heightPixels / 2 + 24 - phase * 0.25 - slope * (offset + 0.5);
            const auto crossings = [&](double vertical) {
                const auto ray = checked(engine::camera::cameraRay(view, (column + 0.5) / drawable.widthPixels,
                                                                   vertical / drawable.heightPixels));
                return checked(world::readSurfaceRay(matter, ray.originMeters, ray.direction)).crossings.size();
            };
            const auto background = offset == 0 ? 2U : 0U;
            const auto sample = std::floor(center) + 0.5;
            require(crossings(center) == background + 2 &&
                        crossings(sample) == background + (std::abs(sample - center) < 0.3 ? 2 : 0),
                    "narrow front centre-sample control");
            require(std::ranges::any_of(plan.rectangles,
                                        [&](const auto& rectangle) {
                                            const auto [left, top, width, heightPixels] = rectangle.drawable;
                                            return rectangle.regionIndices.size() == (offset == 0 ? 2 : 1) &&
                                                   left <= column + drawable.leftPixels &&
                                                   column + drawable.leftPixels < left + width &&
                                                   top <= center + drawable.topPixels - 0.3 &&
                                                   center + drawable.topPixels + 0.3 <= top + heightPixels;
                                        }),
                    "subpixel front lost priority to the side of a resolved plate");
        }
        observe(view, *terrain, *coverage.source.material, phase);
        previous = std::move(plan);
    }
}

inline bool covers(const render::FlightCoveragePlan& plan, unsigned column, unsigned line) {
    return std::ranges::any_of(plan.rectangles, [=](const auto& rectangle) {
        const auto [left, top, width, height] = rectangle.drawable;
        return left <= column && column < left + width && top <= line && line < top + height;
    });
}

inline void checkSplitOwnership() {
    namespace detail = engine::terrainDetail;
    render::FlightCoveragePlan previous{};
    for (unsigned revision : {1U, 2U, 3U, 4U}) {
        ControlPoints points;
        addBox(points, {-4, 16, -4}, {0, 32, 0});
        // At 8 m per pixel the native corner touches only the gap in tile 304.
        const auto body = [&](double right, double up, double radiusMeters = 2.4) {
            addBox(points, {8 * right - radiusMeters, 2048, 8 * up - radiusMeters},
                   {8 * right + radiusMeters, 2049.2, 8 * up + radiusMeters});
        };
        render::FlightCoverageBudget budget{};
        if (revision <= 2) {
            addBox(points, {-512, 4096, -512}, {512, 4200, 512});
            if (revision == 1) {
                body(8, 8);
            } else {
                body(0, 16);
                body(16, 0);
            }
        } else {
            // One narrow patch and the thin sides of a resolved plate share the first tile.
            // The second draw must go to the small or narrow body in the next tile.
            body(2, 14);
            addBox(points, {44, 2048, 12}, {116, 2049.2, 84});
            body(18, 14, revision == 3 ? 6.4 : 2.4);
            budget.maximumRegionDraws = 2;
        }
        engine::test::voxelControl::assignIron(points, 2700);
        const auto coverage = checked(buildCoverage(controlSource(points, revision)));
        auto view = side(coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto selection = checked(detail::selectDetail(coverage, view));
        const std::array tiles{
            std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, {-32, 224, -32})))};
        const auto terrain =
            checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
        previous = checked(render::planFlightCoverage(view, *terrain, budget, revision == 2 ? &previous : nullptr));
        require(previous == checked(render::planFlightCoverage(view, *terrain, budget, &previous)),
                "paused split ownership changed");
        if (revision <= 2) {
            require(covers(previous, 277, 171), "split envelope lost the central plate");
        } else {
            require(previous.budgetExceeded && previous.regionDraws == 2 && covers(previous, 271, 165) &&
                        covers(previous, 287, 165),
                    "resolved neighbour inherited narrow priority");
        }
    }
}

template <typename Observe> void checkSpeedHistory(double displacementMeters, const Observe& observe) {
    render::FlightCoveragePlan previous{};
    for (unsigned revision : {1U, 2U}) {
        ControlPoints points;
        addBox(points, {136, 4096, 136}, {776, 8192, 776});
        const double offset = (revision - 1) * displacementMeters;
        addBox(points, {33.6 + offset, 2048, 81.6}, {38.4 + offset, 2052.8, 86.4});
        engine::test::voxelControl::assignIron(points, 2700);
        const bool admitPage = displacementMeters == 192;
        if (admitPage) {
            ControlPoints wall;
            addBox(wall, {0.75, 16, 1.25}, {6.5, 31, 6.5});
            engine::test::voxelControl::assignIron(wall, 1800);
            points.append_range(wall);
        }
        const auto coverage = checked(buildCoverage(controlSource(points, revision)));
        auto view = side(coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto terrain = prepare(coverage);
        previous = checked(render::planFlightCoverage(view, *terrain, {}, &previous));
        observe(view, *terrain);
        if (revision == 2) {
            // The broad plate remains behind the departed cube at drawable (273,168).
            for (int divisions : {4, 20}) {
                int hits = 0;
                for (int sample = 0; sample < divisions * divisions; ++sample) {
                    const auto ray = checked(engine::camera::cameraRay(
                        view, (260 + (sample % divisions + 0.5) / divisions) / drawable.widthPixels,
                        (149 + (sample / divisions + 0.5) / divisions) / drawable.heightPixels));
                    hits += !checked(world::readSurfaceRay(coverage.source.matter, ray.originMeters, ray.direction))
                                 .crossings.empty();
                }
                require(4 * hits == 3 * divisions * divisions, "departed pixel S01 coverage");
            }
            require(!previous.departedTiles.empty() && covers(previous, 273, 168), "missing departed footprint");
            if (admitPage) {
                namespace detail = engine::terrainDetail;
                const auto selection = checked(detail::selectDetail(coverage, view));
                const engine::voxelGrid::VoxelIndex lower{0, 224, 0};
                require(std::ranges::contains(selection.surfaceTiles, lower), "missing page beside departed footprint");
                const std::array tiles{
                    std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower)))};
                const auto page = checked(
                    render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, terrain.get(), tiles));
                const auto admitted = checked(render::planFlightCoverage(view, *page, {}, &previous));
                // The native guard starts at local column 261. Only columns 259 and 260 remain.
                require(admitted.currentTiles.empty() && admitted.departedTiles == previous.departedTiles &&
                            admitted.rectangles.size() == 1 &&
                            admitted.rectangles.front().drawable == engine::camera::FlightViewport{272, 167, 2, 3},
                        "native guard clipped the visible part of a departed crop or promoted it to current");
                require(admitted == checked(render::planFlightCoverage(view, *page, {}, &admitted)) &&
                            previous == checked(render::planFlightCoverage(view, *terrain, {}, &admitted)),
                        "page admission changed the paused footprint");
                observe(view, *page);
                observe(view, *terrain);
            }
            view.speedMetersPerSecond *= 2;
            auto paused = checked(render::planFlightCoverage(view, *terrain, {}, &previous));
            paused.view = previous.view;
            require(paused == previous, "speed change lost stationary coverage history");
            view.eyeMeters.coordinateX += 0.125;
            require(checked(render::planFlightCoverage(view, *terrain, {}, &previous)).departedTiles.empty(),
                    "camera motion retained departed coverage");
        }
    }
}

template <typename Observe> void checkPageAdmission(const Observe& observe) {
    namespace detail = engine::terrainDetail;
    namespace streaming = engine::voxelStream;
    namespace collision = engine::voxelCollision;
    const auto coverage = checked(buildCoverage(scene(1, -1, true)));
    auto view = side(coverage, {1, 1, 1});
    view.tangentHalfVertical = drawable.heightPixels / 512.;
    const auto selection = checked(detail::selectDetail(coverage, view));
    streaming::Frame frame{};
    frame.source = coverage.source;
    std::vector<engine::voxelGrid::GeometryView> geometries;
    for (const auto coordinate : selection.nativeRegions) {
        auto product = std::make_shared<streaming::RegionProduct>();
        const auto box = streaming::regionBox(coordinate).value();
        product->geometry = checked(engine::voxelGrid::buildGeometry(frame.source.matter, box));
        frame.regions.push_back({coordinate, streaming::RegionStatus::ready, product, {}});
        geometries.push_back(product->geometry);
    }
    frame.collision = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), geometries, {}));
    const auto before = checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, &frame, nullptr));
    const engine::voxelGrid::VoxelIndex lower{0, 32, 0};
    require(std::ranges::contains(selection.surfaceTiles, lower), "page outside selected tiles");
    const std::array tiles{
        std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, lower)))};
    const auto after =
        checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, &frame, before.get(), tiles));
    require(before->native && !before->native->faces.empty() && after->pages.size() == 1 &&
                !after->pages.front().appearance->pageFaces.empty(),
            "missing local or packed detail");
    const auto initial = checked(render::planFlightCoverage(view, *before, {}));
    const auto admitted = checked(render::planFlightCoverage(view, *after, {}, &initial));
    const auto cubePixels = [](const auto& plan) {
        const auto left = drawable.leftPixels + middle - 2;
        return covers(plan, left, drawable.topPixels + row) + covers(plan, left + 1, drawable.topPixels + row);
    };
    observe(frame.source, view, *before, *after);
    require(cubePixels(initial) == 2 && cubePixels(admitted) == 2, "off-axis page removed distant cube");
    render::FlightCoverageBudget limited{};
    limited.maximumNativeBounds = initial.nativeBounds + 1;
    const auto unresolved = checked(render::planFlightCoverage(view, *after, limited));
    require(unresolved.budgetExceeded && !unresolved.incompleteScan && cubePixels(unresolved) == 0 &&
                !unresolved.budgetExcludedTiles.empty(),
            "unverified page published a crop");
    // Isolate page faces from the collision window and align the cold solid with the cube.
    const auto page =
        checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
    view.eyeMeters.coordinateX = 1.75;
    const auto blocked = checked(render::planFlightCoverage(view, *page, {}));
    require(cubePixels(blocked) == 0 && !blocked.nativeExcludedTiles.empty(), "overlapping page did not exclude cube");
}

} // namespace subpixel

void checkSubpixel(GraphicsDevice& graphics);
} // namespace derivean::application::test::flightTerrain
