#include "flight-terrain/FlightControls.hpp"
#include "planetary-light/fn/Evaluate.hpp"
#include "sky/constant/ReflectionExposure.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-render/fn/DrawFlightVoxels.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
namespace detail = engine::terrainDetail;
namespace collision = engine::voxelCollision;
namespace grid = engine::voxelGrid;

// IEC 61966-2-1, see the credited ICC specification. Compare equal-area image
// patches in linear display light. An average of nonlinear codes is diagnostic only.
double decode(int code) {
    const double value = code / 255.;
    return value <= 0.04045 ? value / 12.92 : std::pow((value + 0.055) / 1.055, 2.4);
}

double encode(double value) {
    return 255 * (value <= 0.0031308 ? 12.92 * value : 1.055 * std::pow(value, 1. / 2.4) - 0.055);
}

double checkSlope(GraphicsDevice& graphics, double temperatureKelvin, double edgePixels) {
    // At 45 degrees half the centre samples see the illuminated Y wall and half see the dark Z wall.
    const world::MaterialVolume support{{Vector3Double{-16, -16, 20.03125}, Vector3Double{32, -16, 20.03125},
                                         Vector3Double{-16, 32, -27.96875}, Vector3Double{2, 2, 62}}};
    const auto source = makeSource({engine::test::voxelControl::uniformMatter(support, 0)}, 1, temperatureKelvin);
    const auto coverage = checked(buildCoverage(source));
    const auto tile = std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, {})));
    const auto geometry = checked(grid::buildGeometry(source.matter, tile->box));
    const auto snapshot =
        checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), std::array{geometry}, {}));
    const auto star = checked(engine::planetaryLight::evaluate(source.revision)).light;
    const render::VoxelLighting illumination{
        star.irradianceWattsPerSquareMeter, star.towardStar, 100000, star.distanceMeters, false,
        render::stellarReflectionExposure};
    engine::camera::FlightState state{{}, {1, 0, 0}, {0, 0, 1}, std::numbers::pi / 4};
    constexpr engine::camera::FlightViewport area{0, 0, 1440, 900};
    const auto initial = checked(engine::camera::projectFlight(state, source.revision, area));
    const auto distance = grid::VoxelEdgeMeters * 450 / initial.tangentHalfVertical / edgePixels;
    state.eyeMeters = world::addVectors({2, 2, 2.03125}, world::scaleVector(initial.forward, -distance));
    const auto view = checked(engine::camera::projectFlight(state, source.revision, area));
    const auto selection = checked(detail::selectDetail(coverage, view));
    require(tile->singlePlane && std::ranges::contains(selection.surfaceTiles, tile->box.lower),
            "missing tilted plane");
    const auto exterior = checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr));
    const auto detailed = checked(
        render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, exterior.get(), std::array{tile}));
    const auto coarse = renderImage(graphics, view, *exterior, illumination);
    const auto native = renderImage(graphics, view, *detailed, illumination);
    if (temperatureKelvin == 1800) {
        measureDepth(graphics, view, 720, 450);
    }
    const auto isolated =
        checked(render::prepareFlightTerrain(coverage, {}, nullptr, detailed.get(), std::array{tile}));
    const auto page = renderImage(graphics, view, *isolated, illumination);
    const auto faces = checked(render::prepareVoxelTerrain(std::array{geometry}, *source.material));
    const auto direct =
        readGpuImage(graphics, area.widthPixels, area.heightPixels, {0, 0, 0, 1}, [&](auto* commands, auto* target) {
            return render::drawFlightVoxels(graphics, commands, target, area.widthPixels, area.heightPixels, view,
                                            faces, illumination);
        });
    unsigned displaced = 0, litPixels = 0, fallback = 0, isolatedDifferences = 0, advanced = 0;
    std::array<int, 3> difference{};
    std::array<double, 3> projected{}, referenceLight{}, combined{};
    unsigned lit = 0, dark = 0;
    for (int row = 442; row < 458; ++row) {
        for (int column = 712; column < 728; ++column) {
            const auto ray = checked(engine::camera::pixelRay(view, column, row));
            const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
            const auto hit = snapshot->castRay(
                ray.originMeters, world::addVectors(ray.originMeters, world::scaleVector(ray.direction, distance + 2)),
                collision::CollisionSurface::matterBoundary);
            require(hit.contact && !physical.crossings.empty() &&
                        std::abs(physical.crossings.front().distanceMeters - hit.contact->distanceMeters) <=
                            std::numbers::sqrt3 * grid::VoxelEdgeMeters,
                    "missing common projected wall");
            lit += hit.contact->face == grid::VoxelFace::negativeY;
            dark += hit.contact->face == grid::VoxelFace::negativeZ;
            const auto first = pixel(coarse, column, row);
            const auto second = pixel(native, column, row);
            const auto reference = pixel(direct, column, row);
            displaced += reference != second;
            isolatedDifferences += reference != pixel(page, column, row);
            fallback += first == second;
            advanced += hit.contact->distanceMeters < physical.crossings.front().distanceMeters;
            litPixels += reference[2] > first[2];
            require(reference != Color{}, "independent native raster missed a visible slope face");
            require(first != Color{} && second != Color{}, "slope coverage changed");
            for (std::size_t channel = 0; channel < 3; ++channel) {
                difference[channel] += first[channel] - reference[channel];
                projected[channel] += decode(first[channel]) / 256;
                referenceLight[channel] += decode(reference[channel]) / 256;
                combined[channel] += decode(second[channel]) / 256;
            }
        }
    }
    require(lit == 128 && dark == 128, "unbalanced Y and Z samples");
    std::printf("[flight-terrain] %.0f K %.1f px/edge %u lit %u dark | coarse minus native %.4f %.4f %.4f RGB8\n",
                temperatureKelvin, edgePixels, lit, dark, difference[0] / 256., difference[1] / 256.,
                difference[2] / 256.);
    std::printf("[flight-terrain] native draw | %u brighter than exterior | %u composite mismatches\n", litPixels,
                displaced);
    std::printf("[flight-terrain] page only %u mismatches | combined %u exterior samples | in front of S01 %u\n",
                isolatedDifferences, fallback, advanced);
    require(isolatedDifferences == 0 && displaced == 0, "a single inclined surface was mistaken for a second boundary");
    double worst = 0;
    for (std::size_t channel = 0; channel < 3; ++channel) {
        const double change = encode(projected[channel]) - encode(referenceLight[channel]);
        const double compositeChange = encode(combined[channel]) - encode(referenceLight[channel]);
        worst = std::max({worst, std::abs(change), std::abs(compositeChange)});
        std::printf("[flight-terrain] channel %zu | linear coarse %.7f native %.7f combined %.7f | encoded patch "
                    "difference %.4f, %.4f\n",
                    channel, projected[channel], referenceLight[channel], combined[channel], change, compositeChange);
    }
    return worst;
}
} // namespace

void checkOptics(GraphicsDevice& graphics) {
    double worst = 0;
    for (double temperatureKelvin : {1800., 2700.}) {
        for (double edgePixels : {1., 2.}) {
            worst = std::max(worst, checkSlope(graphics, temperatureKelvin, edgePixels));
        }
    }
    // One output code covers the two independent UNORM roundings on this balanced patch.
    requireNear(worst, 0, 1, "mean brightness change on a balanced 16 by 16 pixel slope");
}
} // namespace derivean::application::test::flightTerrain
