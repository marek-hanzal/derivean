#include "flight-terrain/FlightControls.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <format>
#include <tuple>

namespace derivean::application::test::flightTerrain {
namespace {
constexpr double depthMeters = 8192;
constexpr double frontWidthMeters = 512;
constexpr double stepMeters = 192;
constexpr double movingTopMeters = 768;

engine::voxelStream::Source bodies(double leftMeters, bool wave, bool visible, unsigned revision) {
    ControlPoints points;
    // 8 x 8 km footprint. Lower columns meet, with a continuous change of height between endpoints.
    for (int column = 0; column < 8; ++column) {
        const double lower = -4096 + column * 1024;
        addBox(points, {lower, depthMeters, -640}, {lower + 1024, depthMeters + 8192, -320});
    }
    if (wave) {
        for (auto& point : points) {
            for (auto& vertex : point.extent.cornersMeters) {
                if (vertex.coordinateZ == -320) {
                    vertex.coordinateZ += 96 * std::sin((vertex.coordinateX - leftMeters) / 512);
                }
            }
        }
    }
    // A disconnected background volume is briefly covered by the front, then revealed.
    ControlPoints rear;
    addBox(rear, {-160, depthMeters + 1600, 64}, {160, depthMeters + 1800, 384});
    if (visible) {
        addBox(points, {leftMeters, depthMeters, -96},
               {leftMeters + frontWidthMeters, depthMeters + 32, movingTopMeters});
        addBox(points, {leftMeters + 64, depthMeters + 16, 1024}, {leftMeters + 192, depthMeters + 48, 1152});
    }
    engine::test::voxelControl::assignIron(points, 2700);
    engine::test::voxelControl::assignIron(rear, 1400);
    points.insert(points.begin(), rear.begin(), rear.end());
    const world::SpatialLayout layout{{{-8e6, -8e6, -8e6}, {8e6, 8e6, 8e6}}, 1024, 500000};
    const auto matter = checked(world::makeMatterView(points, revision, layout));
    return {{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
            matter,
            engine::test::voxelControl::ironColumn(matter)};
}

struct Reading {
    double frontPixels = 0;
    double topPixels = 0;
    double coverage = 0;
    double brightness = 0;
};

Reading measure(GraphicsDevice& graphics, const Image& image, const FlightView& view, unsigned scale) {
    const auto [left, top, width, height] = view.viewport;
    const auto row = static_cast<unsigned>(height / 2. - 560 * height / (2 * view.tangentHalfVertical * depthMeters));
    const auto samples = readCoverage(graphics, view);
    Reading result{};
    result.topPixels = height;
    for (unsigned vertical = 0; vertical < height; ++vertical) {
        const auto* line = static_cast<const std::uint8_t*>(image->pixels) + (top + vertical) * image->pitch + left * 3;
        for (unsigned horizontal = 0; horizontal < width; ++horizontal) {
            const auto* sample = line + 3 * horizontal;
            const auto value = sample[0] + sample[1] + sample[2];
            if (value) {
                const double fraction = samples[vertical * width + horizontal] / 16.;
                require(fraction > 0, "visible light escaped the geometric coverage");
                result.topPixels = std::min(result.topPixels, vertical + 1. - fraction);
                if (vertical == row) {
                    result.frontPixels = horizontal + fraction;
                }
                result.coverage += fraction;
                result.brightness += value / 3.;
            }
        }
    }
    result.frontPixels /= scale;
    result.topPixels /= scale;
    result.coverage /= width * height;
    result.brightness /= width * height;
    return result;
}

void sequence(GraphicsDevice& graphics, bool wave) {
    using Clock = std::chrono::steady_clock;
    std::shared_ptr<const render::FlightTerrain> terrain;
    std::optional<Coverage> coverage;
    double maximumPosition = 0, maximumOutline = 0, maximumCoverage = 0, maximumBrightness = 0;
    double maximumSpeed = 0, previousPixels = 0, previousExpected = 0;
    double totalMilliseconds = 0, worstMilliseconds = 0;
    std::size_t uploaded = 0, peak = 0, reused = 0;
    double totalRecord = 0, worstRecord = 0, worstPublication = 0;
    std::vector<Image> playback;
    std::vector<std::tuple<FlightView, std::shared_ptr<const render::FlightTerrain>, Reading>> references;
    Color revealed{};
    constexpr int turns = 16;
    for (int index = 0; index <= 2 * turns; ++index) {
        const int displacement = index <= turns ? index : 2 * turns - index;
        const double left = -1792 + stepMeters * displacement;
        const auto source = bodies(left, wave, true, index + 1);
        const auto committed = Clock::now();
        coverage = checked(buildCoverage(source, coverage ? &*coverage : nullptr));
        terrain = prepare(*coverage, nullptr, terrain.get());
        auto view = side(*coverage, {});
        if (wave) {
            view.eyeMeters.coordinateX = displacement * 24;
            view.tangentHalfVertical *= 1 - displacement / 48.;
        }
        const auto start = Clock::now();
        double recorded = 0;
        auto image = renderImage(graphics, view, *terrain, light, &recorded);
        worstPublication =
            std::max(worstPublication, std::chrono::duration<double, std::milli>(Clock::now() - committed).count());
        totalRecord += recorded;
        worstRecord = std::max(worstRecord, recorded);
        const double milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        totalMilliseconds += milliseconds;
        worstMilliseconds = std::max(worstMilliseconds, milliseconds);
        const auto transfer = graphics.voxelTerrainResources().flight().transfer();
        uploaded += transfer.uploadedBytes;
        peak = std::max(peak, transfer.residentBytes);
        reused += transfer.reusedRegions;
        const auto actual = measure(graphics, image, view, 1);
        references.emplace_back(view, terrain, actual);
        const double edge = left + frontWidthMeters - view.eyeMeters.coordinateX;
        const double focal = drawable.heightPixels / (2 * view.tangentHalfVertical);
        const double expected = drawable.widthPixels / 2. + edge * focal / (depthMeters + (edge < 0 ? 32 : 0));
        maximumPosition = std::max(maximumPosition, std::abs(actual.frontPixels - expected));
        requireNear(actual.frontPixels, expected, 0.51, "front against current committed edge (px)");
        if (index) {
            const int direction = index <= turns ? 1 : -1;
            const double advance = direction * (actual.frontPixels - previousPixels);
            require(advance > 0, "flight front stalled or reversed");
            maximumSpeed = std::max(maximumSpeed, std::abs(advance - direction * (expected - previousExpected)));
        }
        previousPixels = actual.frontPixels;
        previousExpected = expected;
        const auto rear = engine::camera::clipPosition(view, {0, depthMeters + 1600, 224}).value();
        const auto sample =
            pixel(image, drawable.leftPixels + static_cast<int>((1 + rear.coordinateX) * drawable.widthPixels / 2),
                  drawable.topPixels + static_cast<int>((1 - rear.coordinateY) * drawable.heightPixels / 2));
        if (index == 0) {
            revealed = sample;
        } else if (index == 2 * turns) {
            requireSameColor(sample, revealed, 0, "return to the revealed background");
            checkReturnCoverage(graphics, view, *coverage, *terrain, playback.front(), image);
        }
        if (index == turns / 2) {
            require(sample != revealed, "moving front never hid the background");
            requireSameImage(image, renderImage(graphics, view, *terrain));
            require(graphics.voxelTerrainResources().flight().transfer().uploadedBytes == 0, "upload on pause");
            saveImage(image, wave ? "flight-wave" : "flight-front", graphics);
        }
        playback.push_back(std::move(image));
    }
    // The first and last geometry agree. The last draw also refines the
    // preceding footprint. Compare both histories separately, byte for byte.
    const auto restored = checked(buildCoverage(bodies(-1792, wave, true, 34), &*coverage));
    const auto stationary = prepare(restored, nullptr, terrain.get());
    requireSameImage(playback.front(), renderImage(graphics, side(restored, {}), *stationary));
    const auto replay = [&](std::size_t index) {
        const auto& [pose, geometry, reading] = references.at(index);
        return renderImage(graphics, pose, *geometry);
    };
    // Sample one has the same displacement as the penultimate sample.
    static_cast<void>(replay(1));
    requireSameImage(playback.back(), replay(2 * turns));
    for (std::size_t index = 0; index < playback.size(); ++index) {
        const auto name =
            std::format("{}voxel-terrain/flight-{}-{:02}.png", SDL_GetBasePath(), wave ? "wave" : "front", index);
        require(SDL_SavePNG(playback[index].get(), name.c_str()), "flight playback image could not be saved");
    }
    const auto cleared = checked(buildCoverage(bodies(0, wave, false, 35), &*coverage));
    const auto removed = prepare(cleared, nullptr, terrain.get());
    const auto view = side(cleared, {});
    require(measure(graphics, renderImage(graphics, view, *removed), view, 1).frontPixels == 0,
            "ghost front after removal");
    require(graphics.voxelTerrainResources().flight().transfer().releasedRegions > 0,
            "departed volumes still resident");
    // Keep the 2x sequence out of the measured path and its previous visible footprint.
    for (auto& [referenceView, referenceTerrain, actual] : references) {
        referenceView.viewport.widthPixels *= 2;
        referenceView.viewport.heightPixels *= 2;
        const auto reference =
            measure(graphics, renderImage(graphics, referenceView, *referenceTerrain), referenceView, 2);
        maximumOutline = std::max(maximumOutline, std::abs(actual.topPixels - reference.topPixels));
        maximumCoverage = std::max(maximumCoverage, std::abs(actual.coverage - reference.coverage));
        maximumBrightness = std::max(maximumBrightness, std::abs(actual.brightness - reference.brightness));
    }
    std::printf(
        "[flight-terrain] %s | 33 images then 2x reference | front %.4f px | outline %.4f px | speed %.4f "
        "px/sample | "
        "coverage %.6f | mean RGB delta %.4f | upload %zu B | reused %zu | peak %zu B | readback mean %.3f worst %.3f "
        "ms\n",
        wave ? "wave, moving eye and zoom" : "fixed eye", maximumPosition, maximumOutline, maximumSpeed,
        maximumCoverage, maximumBrightness, uploaded, reused, peak, totalMilliseconds / 33, worstMilliseconds);
    std::printf("[flight-terrain] 1x recording CPU mean %.3f worst %.3f ms | committed to "
                "readback worst %.3f ms\n",
                totalRecord / 33, worstRecord, worstPublication);
    require(maximumOutline <= 0.5 && maximumCoverage < 0.005 && maximumBrightness < 1 && maximumSpeed < 1.1 &&
                reused > 0,
            "flight motion exceeded the reference or reuse budget");
}

void checkDeparture(GraphicsDevice& graphics) {
    const auto occupied = checked(buildCoverage(bodies(-1792, false, true, 1)));
    const auto empty = checked(buildCoverage(bodies(-1792, false, false, 2)));
    const auto initial = prepare(occupied);
    const auto next = prepare(empty);
    const auto first = side(occupied, {});
    const auto second = side(empty, {});
    const auto& resources = graphics.voxelTerrainResources().flight();
    static_cast<void>(renderImage(graphics, first, *initial));
    const auto reference = renderImage(graphics, second, *next);
    const auto departed = resources.coverage().plan.departedTiles;
    require(!departed.empty(), "missing source footprint in a direct transition");
    static_cast<void>(renderImage(graphics, first, *initial));
    auto resized = second;
    resized.viewport.widthPixels += 128;
    require(render::prepareFlightDraw(graphics, 672, 348, resized, *next), "could not prepare an abandoned resize");
    // No submission for this preparation. The next frame must use the last visible footprint.
    const auto recovered = renderImage(graphics, second, *next);
    const auto& after = resources.coverage().plan.departedTiles;
    std::printf("[flight-terrain] interrupted coverage | %zu departed, %zu after unsubmitted resize\n", departed.size(),
                after.size());
    require(after == departed, "an unsubmitted resize replaced the last visible footprint");
    requireSameImage(reference, recovered);
}
} // namespace

void checkMotion(GraphicsDevice& graphics) {
    sequence(graphics, false);
    sequence(graphics, true);
    checkDeparture(graphics);
}
} // namespace derivean::application::test::flightTerrain
