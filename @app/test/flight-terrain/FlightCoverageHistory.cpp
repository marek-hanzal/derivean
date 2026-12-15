#include "flight-terrain/FlightSubpixel.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
// Independent calculation for the front-facing plane at the end of the fixed-eye
// path. All changed samples must be on that plane, without any missing area.
using Channels = std::array<double, 3>;

Channels planeSample(const FlightView& view, const Coverage& coverage, const render::FlightTerrain& terrain,
                     double column, double row) {
    const auto ray =
        checked(engine::camera::cameraRay(view, column / view.viewport.widthPixels, row / view.viewport.heightPixels));
    const auto matter = checked(world::readSurfaceRay(coverage.source.matter, ray.originMeters, ray.direction));
    require(!matter.crossings.empty() && matter.crossings.front().entering, "a return color sample missed the front");
    const auto& front = matter.crossings.front();
    requireNear(front.positionMeters.coordinateY, 8192, 1e-8, "return sample plane (m)");
    for (const auto& region : terrain.regions) {
        for (std::size_t index = 0; index < region->triangles.size(); ++index) {
            if (region->source->triangles[index].point != front.point) {
                continue;
            }
            const auto& [reflectance, emission] = region->triangles[index].material;
            // Direct incidence on -Y. Modified Phong and peak display response from docs/voxel-render.md.
            const double gloss = emission[3];
            const double exponent = 1 + 127 * std::pow(1. - reflectance[3], 2);
            const double highlight = gloss * (1 + 0.5 * exponent) * std::pow(ray.direction.coordinateY, exponent);
            Channels radiance{};
            for (std::size_t channel = 0; channel < radiance.size(); ++channel) {
                radiance[channel] = emission[channel] + light.irradianceWattsPerSquareMeter / std::numbers::pi *
                                                            ((1 - gloss) * reflectance[channel] + highlight);
            }
            const double scale = light.halfResponseWattsPerSquareMeterSteradian + std::ranges::max(radiance);
            for (double& channel : radiance) {
                channel /= scale;
            }
            return radiance;
        }
    }
    throw std::runtime_error("missing optical point at return sample");
}

void checkReturnColor(const FlightView& view, const Coverage& coverage, const render::FlightTerrain& terrain,
                      unsigned column, unsigned row, Color cold, Color returned) {
    const auto center = planeSample(view, coverage, terrain, column + 0.5, row + 0.5);
    Channels integral{};
    for (unsigned sample = 0; sample < 16; ++sample) {
        const auto sampleColumn = sample % 4;
        const auto sampleRow = sample / 4;
        const auto color =
            planeSample(view, coverage, terrain, column + (sampleColumn + 0.5) / 4, row + (sampleRow + 0.5) / 4);
        for (std::size_t channel = 0; channel < integral.size(); ++channel) {
            integral[channel] += color[channel] / 16;
        }
    }
    // A positive unit-range binary16 channel has spacing at most 2^-11. Include
    // directed rounding before the sum and the final UNORM8 quantizer. These
    // bounds are for each specific channel, not an allowance on RGB differences.
    const auto encode = [](double value) {
        return 255 * (1.055 * std::pow(value, 1. / 2.4) - 0.055);
    };
    for (std::size_t channel = 0; channel < integral.size(); ++channel) {
        if (cold[channel] == returned[channel]) {
            continue;
        }
        const auto value = integral[channel];
        require(center[channel] >= 0.5 && value >= 0.5, "unexpected return fixture response");
        const auto lower = std::round(encode(value - 0x1p-11));
        const auto upper = std::round(encode(value + 0x1p-11));
        std::printf("[flight-terrain] return sample (%u,%u) channel %zu | center %.5f area %.5f | codes %d -> %d, area "
                    "bounds %.0f..%.0f\n",
                    column + view.viewport.leftPixels, row + view.viewport.topPixels, channel, encode(center[channel]),
                    encode(value), cold[channel], returned[channel], lower, upper);
        require(cold[channel] == std::round(encode(center[channel])) && returned[channel] >= lower &&
                    returned[channel] <= upper,
                "return color outside direct center or linear area reference");
    }
}
} // namespace

void checkReturnCoverage(GraphicsDevice& graphics, const FlightView& view, const Coverage& source,
                         const render::FlightTerrain& terrain, const Image& cold, const Image& returned) {
    const auto& plan = graphics.voxelTerrainResources().flight().coverage().plan;
    const auto coverage = readCoverage(graphics, view);
    std::size_t changes = 0;
    int peak = 0;
    for (int row = 0; row < cold->h; ++row) {
        for (int column = 0; column < cold->w; ++column) {
            const auto first = pixel(cold, column, row);
            const auto last = pixel(returned, column, row);
            if (first == last) {
                continue;
            }
            const auto localColumn = column - view.viewport.leftPixels;
            const auto localRow = row - view.viewport.topPixels;
            const auto changedSupport = std::ranges::any_of(plan.departedTiles, [&](const auto& crop) {
                return localColumn - crop.leftPixels < crop.widthPixels &&
                       localRow - crop.topPixels < crop.heightPixels;
            });
            require(changedSupport && subpixel::covers(plan, column, row),
                    "flight return changed outside the preceding footprint");
            require(coverage.at(localRow * view.viewport.widthPixels + localColumn) == 16,
                    "departed crop changed front coverage");
            checkReturnColor(view, source, terrain, localColumn, localRow, first, last);
            ++changes;
            for (std::size_t channel = 0; channel < first.size(); ++channel) {
                peak = std::max(peak, std::abs(first[channel] - last[channel]));
            }
            if (changes == 1) {
                std::printf("[flight-terrain] return crop (%d,%d) | red %d -> %d, covered %u/16\n", column, row,
                            first[0], last[0],
                            static_cast<unsigned>(coverage.at(localRow * view.viewport.widthPixels + localColumn)));
            }
        }
    }
    std::printf("[flight-terrain] cold vs returned | %zu changed inside departed support, peak %d RGB8\n", changes,
                peak);
}

void checkCoverageHistory(GraphicsDevice& graphics) {
    auto& resources = graphics.voxelTerrainResources().flight();
    const auto observe = [&](const FlightView& view, const render::FlightTerrain& terrain) {
        const auto first = renderImage(graphics, view, terrain, subpixel::emissionOnly);
        if (view.revision.revision != 2) {
            return;
        }
        constexpr auto offset = 149 * drawable.widthPixels + 260;
        const auto initial = readCoverage(graphics, view).at(offset);
        const auto departed = resources.coverage().plan.departedTiles;
        require(initial == 12 && !departed.empty(), "missing 75 percent history control before map");
        // Prepare a different projection but switch to the map before publishing it.
        auto proposed = view;
        proposed.eyeMeters.coordinateX += 0.125;
        require(render::prepareFlightDraw(graphics, first->w, first->h, proposed, terrain),
                "rejected abandoned proposal");
        resources.publishCoverage(false);
        const auto returned = renderImage(graphics, view, terrain, subpixel::emissionOnly);
        const auto after = readCoverage(graphics, view).at(offset);
        std::printf("[flight-terrain] map return (273,168) | samples %u -> %u of 16, red %d -> %d\n",
                    static_cast<unsigned>(initial), static_cast<unsigned>(after), pixel(first, 273, 168)[0],
                    pixel(returned, 273, 168)[0]);
        require(initial == after && resources.coverage().plan.departedTiles == departed,
                "map changed the last published flight footprint");
        requireSameImage(first, returned);
    };
    // Move the 0.6 px cube within tile 304, then repeat across its boundary.
    subpixel::checkSpeedHistory(64, observe);
    subpixel::checkSpeedHistory(192, observe);
}
} // namespace derivean::application::test::flightTerrain
