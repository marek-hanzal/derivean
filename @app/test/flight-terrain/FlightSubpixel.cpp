#include "flight-terrain/FlightSubpixel.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-material/constant/VoxelAppearance.hpp"
#include <cmath>
#include <cstdio>
#include <numeric>

namespace derivean::application::test::flightTerrain {
namespace {
using Source = engine::voxelStream::Source;
constexpr int middle = drawable.widthPixels / 2;
constexpr int row = drawable.heightPixels / 2 - 1;
constexpr int radius = 3;
using Strip = std::array<double, 2 * radius>;

Source scene(unsigned revision, ControlPoints points, ControlPoints screen) {
    engine::test::voxelControl::assignIron(screen, 1800);
    engine::test::voxelControl::assignIron(points, 2700);
    screen.append_range(points);
    const auto matter =
        checked(world::makeMatterView(screen, revision, {{{-4096, 0, -2048}, {4096, 9216, 2048}}, 1024, 4096}));
    return {{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
            matter,
            engine::test::voxelControl::ironColumn(matter)};
}

// Linear sRGB relative luminance, IEC 61966-2-1 and BT.709 (docs/credits.md).
double luminance(double red, double green, double blue) {
    return 0.2126 * red + 0.7152 * green + 0.0722 * blue;
}

double fullPixel(const simulation::thermodynamics::ThermodynamicState& state) {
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

double decodedLuminance(Color color) {
    const auto linear = [](int code) {
        const double channel = code / 255.;
        return channel <= 0.04045 ? channel / 12.92 : std::pow((channel + 0.055) / 1.055, 2.4);
    };
    return luminance(linear(color[0]), linear(color[1]), linear(color[2]));
}

Strip readStrip(const Image& image) {
    Strip result{};
    for (int column = 0; column < 2 * radius; ++column) {
        const auto color = pixel(image, drawable.leftPixels + middle - radius + column, drawable.topPixels + row);
        result[column] = decodedLuminance(color);
    }
    return result;
}

struct Reference {
    Strip visible{};
    double hidden = 0;
};

Reference integrate(const Source& source, const FlightView& view, int subdivisions) {
    Reference result;
    const double weight = 1. / (subdivisions * subdivisions);
    for (int column = 0; column < 2 * radius; ++column) {
        for (int vertical = 0; vertical < subdivisions; ++vertical) {
            for (int horizontal = 0; horizontal < subdivisions; ++horizontal) {
                const auto ray = checked(engine::camera::cameraRay(
                    view, (middle - radius + column + (horizontal + 0.5) / subdivisions) / drawable.widthPixels,
                    (row + (vertical + 0.5) / subdivisions) / drawable.heightPixels));
                const auto reading = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
                if (reading.crossings.empty()) {
                    continue;
                }
                const auto& first = reading.crossings.front();
                require(first.entering, "subpixel camera inside control matter");
                if (first.positionMeters.coordinateY >= 8192) {
                    result.visible[column] += weight;
                } else if (reading.crossings.size() == 4) {
                    result.hidden += weight;
                }
            }
        }
    }
    return result;
}

double area(const Strip& values) {
    return std::accumulate(values.begin(), values.end(), 0.);
}

double centroid(const Strip& values) {
    double moment = 0;
    for (int column = 0; column < 2 * radius; ++column) {
        moment += (column - radius + 0.5) * values[column];
    }
    return moment / area(values);
}

double difference(const Strip& first, const Strip& second) {
    double sum = 0;
    for (std::size_t column = 0; column < first.size(); ++column) {
        sum += std::abs(first[column] - second[column]);
    }
    return sum;
}

// This front can miss every pixel centre. Its middle six columns are hidden
// by real foreground matter. A quarter-pixel camera shift exercises reprojection.
void checkFront(GraphicsDevice& graphics) {
    for (unsigned phase = 0; phase <= 4; ++phase) {
        ControlPoints points;
        const double height = -768. + phase * 8.;
        addBox(points, {-1024, 8192, height - 9.6}, {1024, 8192.125, height + 9.6});
        const double slope = phase < 2 ? 0. : 0.125;
        for (auto& point : points) {
            for (auto& corner : point.extent.cornersMeters) {
                corner.coordinateZ += slope * corner.coordinateX;
            }
        }
        ControlPoints screen;
        addBox(screen, {-64, 4096, -480}, {64, 4100, -272});
        const auto coverage = checked(buildCoverage(scene(phase + 1, points, screen)));
        const auto& matter = coverage.source.matter;
        const double eyeHeight = phase < 2 ? 0. : 8.;
        auto view = side(coverage, {0, 0, eyeHeight});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto terrain = prepare(coverage);
        const auto& material = *coverage.source.material;
        const auto image = renderImage(graphics, view, *terrain, emissionOnly);
        const auto cold = pixel(image, drawable.leftPixels + middle, drawable.topPixels + 179);
        requireNear(decodedLuminance(cold), fullPixel(material.front()), 0.001, "cold screen linear Y");
        const auto hot = fullPixel(material.back());
        for (int offset = -31; offset <= 30; ++offset) {
            if (offset == -4 || offset == 3) {
                continue;
            }
            const auto column = middle + offset;
            const auto center = drawable.heightPixels * 0.5 + (eyeHeight - height) / 32 - slope * (offset + 0.5);
            const auto ray = checked(
                engine::camera::cameraRay(view, (column + 0.5) / drawable.widthPixels, center / drawable.heightPixels));
            const auto reading = checked(world::readSurfaceRay(matter, ray.originMeters, ray.direction));
            const bool hidden = offset >= -3 && offset <= 2;
            require(!reading.crossings.empty(), "missing front");
            requireNear(reading.crossings.front().positionMeters.coordinateY, hidden ? 4096 : 8192, 1e-8,
                        "front depth (m)");
            double area = 0;
            for (int line = 178; line <= 188; ++line) {
                const auto sample = pixel(image, drawable.leftPixels + column, drawable.topPixels + line);
                if (hidden) {
                    requireSameColor(sample, cold, 0, "narrow front leaked through screen");
                } else {
                    area += decodedLuminance(sample) / hot;
                }
            }
            // A 0.6 px front spans two or three of four vertical samples.
            if (!hidden) {
                require(area >= 0.48 && area <= 0.77, "missing or unstable narrow front");
            }
        }
    }
}
} // namespace

void checkSubpixel(GraphicsDevice& graphics) {
    checkFront(graphics);
    constexpr int turn = 16;
    std::vector<Image> outward;
    Image background{nullptr, SDL_DestroySurface};
    double minimum = 1, maximum = 0, worstArea = 0, worstPosition = 0, worstQuadrature = 0;
    unsigned centerMisses = 0;
    for (int frame = -1; frame <= 2 * turn + 1; ++frame) {
        const int phase = turn - std::abs(frame - turn);
        ControlPoints cube, screen;
        addBox(screen, {6.4, 4096, -16}, {25.6, 4100, 32});
        if (phase >= 0) {
            // At 256 px focal length this cube covers 0.6 x 0.6 px.
            const double centerMeters = (phase * 0.25 - 2) * 32;
            addBox(cube, {centerMeters - 9.6, 8192, 6.4}, {centerMeters + 9.6, 8211.2, 25.6});
        }
        const auto source = scene(frame + 2, cube, screen);
        const auto coverage = checked(buildCoverage(source));
        auto view = side(coverage, {});
        view.tangentHalfVertical = drawable.heightPixels / 512.;
        const auto terrain = prepare(coverage);
        auto image = renderImage(graphics, view, *terrain, emissionOnly);
        if (!background) {
            background = std::move(image);
        } else if (phase < 0) {
            requireSameImage(background, image);
        }
        if (phase < 0) {
            continue;
        }
        const auto reference = integrate(source, view, 20);
        const auto& expected = reference.visible;
        // Front edges lie on twentieth-pixel boundaries. Perspective adds under
        // 2.3 * 19.2 / 8192 px horizontally and 0.8 * 19.2 / 8192 vertically.
        requireNear(area(expected) + reference.hidden, 0.36, 1e-12, "S01 projected cube (px^2)");
        worstQuadrature = std::max(worstQuadrature, difference(expected, integrate(source, view, 16).visible));
        centerMisses += area(expected) > 0 && area(integrate(source, view, 1).visible) == 0;
        // The moving volume only replaces vacuum. Isolate that light after sRGB decoding.
        Strip observed = readStrip(image);
        const auto baseline = readStrip(background);
        const auto hot = fullPixel(source.material->back());
        for (std::size_t column = 0; column < observed.size(); ++column) {
            observed[column] = (observed[column] - baseline[column]) / hot;
        }
        if (area(expected) > 0) {
            require(area(observed) > 0, "visible subpixel volume disappeared");
            worstPosition = std::max(worstPosition, std::abs(centroid(observed) - centroid(expected)));
        } else {
            requireSameImage(background, image);
        }
        worstArea = std::max(worstArea, difference(observed, expected));
        if (reference.hidden == 0) {
            minimum = std::min(minimum, area(observed));
            maximum = std::max(maximum, area(observed));
        }
        if (frame == 2) {
            requireSameImage(image, renderImage(graphics, view, *terrain, emissionOnly));
        }
        if (frame <= turn) {
            outward.push_back(std::move(image));
        } else {
            requireSameImage(outward[phase], image);
        }
    }
    std::printf("[flight-terrain] subpixel | %u centre misses | worst area %.5f quadrature %.5f px^2 position %.5f px "
                "| unoccluded %.5f..%.5f px^2\n",
                centerMisses, worstArea, worstQuadrature, worstPosition, minimum, maximum);
    require(centerMisses > 0, "control must pass between centre rays");
    // 4x4 can resolve 0.25 or 0.375 for 0.36. Count omitted and misplaced
    // energy together and keep position error below the 0.25 px input increment.
    requireNear(worstArea, 0, 0.125, "subpixel coverage error (px^2)");
    requireNear(maximum - minimum, 0, 0.125, "subpixel modulation (px^2)");
    requireNear(worstPosition, 0, 0.2, "subpixel centroid error (px)");
}
} // namespace derivean::application::test::flightTerrain
