#include "flight-terrain/FlightControls.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
constexpr double depthMeters = 8192;
constexpr double frontWidthMeters = 512;
constexpr double stepMeters = 192;
constexpr double movingTopMeters = 768;

ControlPoints bodies(double leftMeters, bool wave, bool visible) {
    ControlPoints points;
    // 8 x 8 km footprint. Lower columns meet, with a continuous change of height between endpoints.
    for (int column = 0; column < 8; ++column) {
        const double lower = -4096 + column * 1024;
        const double top = wave ? -320 + 96 * std::sin((lower - leftMeters) / 512) : -320;
        addBox(points, {lower, depthMeters, -640}, {lower + 1024, depthMeters + 8192, top});
    }
    // A disconnected background volume is briefly covered by the front, then revealed.
    addBox(points, {-160, depthMeters + 1600, 64}, {160, depthMeters + 1800, 384});
    if (visible) {
        addBox(points, {leftMeters, depthMeters, -96},
               {leftMeters + frontWidthMeters, depthMeters + 32, movingTopMeters});
        addBox(points, {leftMeters + 64, depthMeters + 16, 1024}, {leftMeters + 192, depthMeters + 48, 1152});
    }
    return points;
}

struct Reading {
    double frontPixels = 0;
    double topPixels = 0;
    double coverage = 0;
    double brightness = 0;
};

Reading measure(const Image& image, const FlightView& view, unsigned scale) {
    const auto [left, top, width, height] = view.viewport;
    const auto row = static_cast<unsigned>(height / 2. - 560 * height / (2 * view.tangentHalfVertical * depthMeters));
    Reading result{};
    result.topPixels = height;
    for (unsigned vertical = 0; vertical < height; ++vertical) {
        const auto* line = static_cast<const std::uint8_t*>(image->pixels) + (top + vertical) * image->pitch + left * 3;
        for (unsigned horizontal = 0; horizontal < width; ++horizontal) {
            const auto* sample = line + 3 * horizontal;
            const auto value = sample[0] + sample[1] + sample[2];
            if (value) {
                result.topPixels = std::min(result.topPixels, static_cast<double>(vertical));
                if (vertical == row) {
                    result.frontPixels = horizontal + 1;
                }
                result.coverage += 1;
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
    double totalRecord = 0, worstRecord = 0;
    constexpr int turns = 16;
    for (int index = 0; index <= 2 * turns; ++index) {
        const int displacement = index <= turns ? index : 2 * turns - index;
        const double left = -1792 + stepMeters * displacement;
        const auto source = makeSource(bodies(left, wave, true), index + 1, 2400);
        coverage = checked(buildCoverage(source, coverage ? &*coverage : nullptr));
        terrain = prepare(*coverage, nullptr, terrain.get());
        auto view = side(*coverage, {});
        if (wave) {
            view.eyeMeters.coordinateX = displacement * 24;
            view.tangentHalfVertical *= 1 - displacement / 48.;
        }
        const auto start = Clock::now();
        double recorded = 0;
        const auto image = renderImage(graphics, view, *terrain, light, &recorded);
        totalRecord += recorded;
        worstRecord = std::max(worstRecord, recorded);
        const double milliseconds = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
        totalMilliseconds += milliseconds;
        worstMilliseconds = std::max(worstMilliseconds, milliseconds);
        const auto transfer = graphics.voxelTerrainResources().flight().transfer();
        uploaded += transfer.uploadedBytes;
        peak = std::max(peak, transfer.residentBytes);
        reused += transfer.reusedRegions;
        const auto actual = measure(image, view, 1);
        auto referenceView = view;
        referenceView.viewport.widthPixels *= 2;
        referenceView.viewport.heightPixels *= 2;
        const auto reference = measure(renderImage(graphics, referenceView, *terrain), referenceView, 2);
        const double edge = left + frontWidthMeters - view.eyeMeters.coordinateX;
        const double focal = drawable.heightPixels / (2 * view.tangentHalfVertical);
        const double expected = drawable.widthPixels / 2. + edge * focal / (depthMeters + (edge < 0 ? 32 : 0));
        maximumPosition = std::max(maximumPosition, std::abs(actual.frontPixels - expected));
        maximumOutline = std::max(maximumOutline, std::abs(actual.topPixels - reference.topPixels));
        maximumCoverage = std::max(maximumCoverage, std::abs(actual.coverage - reference.coverage));
        maximumBrightness = std::max(maximumBrightness, std::abs(actual.brightness - reference.brightness));
        requireNear(actual.frontPixels, expected, 0.51, "front against current committed edge (px)");
        if (index) {
            const int direction = index <= turns ? 1 : -1;
            const double advance = direction * (actual.frontPixels - previousPixels);
            require(advance > 0, "flight front stalled or reversed");
            maximumSpeed = std::max(maximumSpeed, std::abs(advance - direction * (expected - previousExpected)));
        }
        previousPixels = actual.frontPixels;
        previousExpected = expected;
        if (index == turns / 2) {
            requireSameImage(image, renderImage(graphics, view, *terrain));
            require(graphics.voxelTerrainResources().flight().transfer().uploadedBytes == 0, "upload on pause");
            saveImage(image, wave ? "flight-wave" : "flight-front", graphics);
        }
    }
    const auto cleared = checked(buildCoverage(makeSource(bodies(0, wave, false), 34), &*coverage));
    const auto removed = prepare(cleared, nullptr, terrain.get());
    const auto view = side(cleared, {});
    require(measure(renderImage(graphics, view, *removed), view, 1).frontPixels == 0, "ghost front after removal");
    require(graphics.voxelTerrainResources().flight().transfer().releasedRegions > 0,
            "departed volumes still resident");
    std::printf(
        "[flight-terrain] %s | 33 images + 2x reference | front %.4f px | outline %.4f px | speed %.4f px/sample | "
        "coverage %.6f | mean RGB delta %.4f | upload %zu B | reused %zu | peak %zu B | readback mean %.3f worst %.3f "
        "ms\n",
        wave ? "wave, moving eye and zoom" : "fixed eye", maximumPosition, maximumOutline, maximumSpeed,
        maximumCoverage, maximumBrightness, uploaded, reused, peak, totalMilliseconds / 33, worstMilliseconds);
    std::printf("[flight-terrain] recording CPU mean %.3f worst %.3f ms\n", totalRecord / 33, worstRecord);
    require(maximumOutline <= 0.5 && maximumCoverage < 0.005 && maximumBrightness < 1 && maximumSpeed < 1.1 &&
                reused > 0,
            "flight motion exceeded the reference or reuse budget");
}

// Same separated 8 km by 8 km workload as the CPU region update measurement.
Coverage blocks(unsigned moved, unsigned revision, const Coverage* previous) {
    ControlPoints shapes;
    for (unsigned index = 0; index < 64; ++index) {
        const double left = 1000. * (index % 8) - 4000;
        const unsigned row = index / 8;
        const double lower = 1000. * row - 4000;
        const double bottom = index < moved ? 100. : 0.;
        addBox(shapes, {left, lower, bottom}, {left + 960, lower + 960, bottom + 10});
    }
    return checked(buildCoverage(makeSource(std::move(shapes), revision), previous));
}

void transferCost(GraphicsDevice& graphics) {
    using Clock = std::chrono::steady_clock;
    const auto base = blocks(0, 1, nullptr);
    const auto one = blocks(1, 2, &base);
    const auto all = blocks(64, 3, &one);
    auto& resources = graphics.voxelTerrainResources().flight();
    resources.clear();
    std::shared_ptr<const render::FlightTerrain> terrain;
    const auto draw = [&](const Coverage& coverage, const char* stage, std::size_t changed) {
        const auto view = checked(engine::camera::projectFlight(
            {{0, 0, 8192}, {1, 0, 0}, {0, 0, 1}, -std::numbers::pi / 2}, coverage.source.revision, {0, 0, 1440, 900}));
        const auto start = Clock::now();
        if (!terrain || coverage.source.revision != terrain->revision) {
            terrain = prepare(coverage, nullptr, terrain.get());
        }
        const auto ready = Clock::now();
        double recorded = 0;
        auto image = renderImage(graphics, view, *terrain, {200000, {0, 0, 1}}, &recorded);
        const auto end = Clock::now();
        const auto transfer = resources.transfer();
        std::printf("[flight-terrain] 64 blocks 1440x900 | %s | pack %.4f record %.4f draw+readback %.4f ms | "
                    "uploaded %zu regions %zu B | reused %zu | released %zu | resident %zu B\n",
                    stage, std::chrono::duration<double, std::milli>(ready - start).count(), recorded,
                    std::chrono::duration<double, std::milli>(end - ready).count(), transfer.uploadedRegions,
                    transfer.uploadedBytes, transfer.reusedRegions, transfer.releasedRegions, transfer.residentBytes);
        require(transfer.uploadedRegions == changed && transfer.reusedRegions == 64 - changed,
                "unexpected number of device uploads on a stationary camera");
        return image;
    };
    const auto initial = draw(base, "cold payload", 64);
    requireSameImage(initial, draw(base, "paused", 0));
    draw(one, "one moved", 1);
    draw(all, "remaining moved", 63);
    draw(blocks(0, 4, &all), "all moved back", 64);
}
} // namespace

void checkMotion(GraphicsDevice& graphics) {
    transferCost(graphics);
    sequence(graphics, false);
    sequence(graphics, true);
}
} // namespace derivean::application::test::flightTerrain
