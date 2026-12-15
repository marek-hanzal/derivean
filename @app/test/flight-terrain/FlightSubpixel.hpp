#pragma once
#include "flight-coverage/fn/PlanFlightCoverage.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-material/constant/VoxelAppearance.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::application::test::flightTerrain {
namespace subpixel {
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
        const auto matter = checked(world::makeMatterView(points, revision, layout));
        const auto coverage =
            checked(buildCoverage({{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
                                   matter,
                                   engine::test::voxelControl::ironColumn(matter)}));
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

} // namespace subpixel

void checkSubpixel(GraphicsDevice& graphics);
} // namespace derivean::application::test::flightTerrain
