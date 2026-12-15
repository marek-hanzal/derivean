#include "flight-terrain/FlightControls.hpp"
#include "planet/fn/LocalTerrainInterface.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "terrain-detail/fn/SelectDetail.hpp"
#include "terrain-surface/fn/BuildSurfaceTile.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
namespace {
namespace grid = engine::voxelGrid;
using engine::voxelCollision::CollisionSurface;
constexpr engine::camera::FlightViewport viewport{0, 0, 1089, 725};

void checkCorner(GraphicsDevice& graphics) {
    // At Z=8 the ray enters through the front, just below the top at Y=0.062.
    // Quantization lowers the top to Y=0. The first native entry is now through the top.
    ControlPoints points;
    addBox(points, {-0.5, -0.5, 8}, {0.5, 0.062, 13});
    const auto source = makeSource(points, 1, 1800);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-3, -5, 63}, {4, 3, 90}});
    const auto terrain = prepare(coverage, &frame);
    const auto standalone = checked(render::prepareFlightTerrain(coverage, {}, &frame));
    const render::VoxelLighting illumination{200000, {0, 1, 0}, 10000};
    for (double offset : {0., -0.015625, 0.015625}) {
        const auto view = checked(engine::camera::projectFlight(
            {{offset, 1.861, 0}, {-1, 0, 0}, {0, 1, 0}, -std::asin(9. / 41), 1}, source.revision, viewport));
        const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
        const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
        require(physical.crossings.size() == 2 && physical.crossings.front().entering, "missing front of box");
        const auto& first = physical.crossings.front();
        requireNear(first.distanceMeters, 8.2 - view.nearMeters, 1e-10, "front of box (m)");
        const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, 11));
        const auto hit = frame.collision->castRay(ray.originMeters, end);
        require(hit.contact && hit.contact->face == grid::VoxelFace::positiveY &&
                    hit.contact->voxel.coordinateY == -1 && hit.contact->voxel.coordinateZ == 66 &&
                    ownsFlightInterface(*terrain, ray, *hit.contact, first),
                "missing native entry through box top");
        requireNear(hit.contact->distanceMeters, 1.861 * 41 / 9 - view.nearMeters, 1e-6, "box top (m)");
        const auto exterior = pixel(renderImage(graphics, view, *prepare(coverage), illumination), 544, 362);
        const auto reference = pixel(renderImage(graphics, view, *standalone, illumination), 544, 362);
        const auto expectedDepth = readNativeDistance(graphics, view, 544, 362);
        const auto combined = pixel(renderImage(graphics, view, *terrain, illumination), 544, 362);
        const auto depth = readNativeDistance(graphics, view, 544, 362);
        std::printf("[flight-terrain] corner X %.6f | front %.9f m top %.9f m native %.9f m red %d/%d/%d\n", offset,
                    first.distanceMeters, hit.contact->distanceMeters, depth, exterior[0], reference[0], combined[0]);
        measureDepth(graphics, view, 544, 362);
        require(exterior != reference && expectedDepth > 0 &&
                    wallErrorPixels(view, ray, expectedDepth, &Vector3Double::coordinateY, 0) < 1. / 256,
                "invalid corner reference");
        require(combined == reference && depth == expectedDepth, "lost the first native step around a corner");
        checkSelection(frame, view, coverage, true);
    }
}

void checkReentry(GraphicsDevice& graphics) {
    // The shallow S01 entrance is just beyond near. The voxel containing near is already full.
    // Both the earlier +X exit and the later +Z entry belong to the same tetrahedron.
    const world::MaterialVolume support{{Vector3Double{-14, -2513.3 / 420, 48}, Vector3Double{14, 2686.7 / 420, -48},
                                         Vector3Double{-20, -953.3 / 420, 0}, Vector3Double{0, -20, 0}}};
    const auto source = makeSource({engine::test::voxelControl::uniformMatter(support, 0)}, 1, 1800);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = nativeFrame(source, {{-10, -1, -5}, {3, 2, 6}});
    const auto terrain = prepare(coverage, &frame);
    const auto view = checked(engine::camera::projectFlight(
        {{-0.87375, 0.0625, 0.4240625}, {0, -1, 0}, {0, 0, 1}, -std::asin(0.6), 1}, source.revision, viewport));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    require(physical.crossings.size() == 2 && physical.crossings.front().entering &&
                !physical.crossings.back().entering,
            "missing oblique exterior");
    const auto& first = physical.crossings.front();
    requireNear(first.distanceMeters, 0.0078125, 1e-10, "shallow entrance (m)");
    const auto end = world::addVectors(ray.originMeters, world::scaleVector(ray.direction, 1.8));
    const auto exit = frame.collision->castRay(ray.originMeters, end);
    const auto reentry =
        frame.collision->castRay(ray.originMeters, end, CollisionSurface::matterBoundary, [](const auto& contact) {
            return contact.face == grid::VoxelFace::positiveZ;
        });
    require(exit.contact && exit.contact->face == grid::VoxelFace::positiveX &&
                ownsFlightInterface(*terrain, ray, *exit.contact, first) && reentry.contact &&
                ownsFlightInterface(*terrain, ray, *reentry.contact, first),
            "missing staircase across one source");
    requireNear(exit.contact->distanceMeters, 1.0765625, 1e-6, "first native exit (m)");
    requireNear(reentry.contact->distanceMeters, 1.1078125, 1e-6, "second native entry (m)");
    require(reentry.contact->distanceMeters < physical.crossings.back().distanceMeters, "reentry beyond second S01");
    const render::VoxelLighting illumination{200000, {0, 0, 1}, 10000};
    const auto exterior = pixel(renderImage(graphics, view, *prepare(coverage), illumination), 544, 362);
    const auto combined = pixel(renderImage(graphics, view, *terrain, illumination), 544, 362);
    const auto native = readNativeDistance(graphics, view, 544, 362);
    std::printf("[flight-terrain] shallow first %.9f m exit %.9f m reentry %.9f m native %.9f m red %d/%d\n",
                first.distanceMeters, exit.contact->distanceMeters, reentry.contact->distanceMeters, native,
                exterior[0], combined[0]);
    measureDepth(graphics, view, 544, 362);
    require(native == 0 && combined == exterior, "reentry on a rear step replaced the first crossing");
    checkSelection(frame, view, coverage, false);
}

// A 0.6 px strip crosses the sky and a wall at 8 m. Its centre falls
// between pixel centres at phase zero, leaving only the 4x4 samples.
void checkStrip(GraphicsDevice& graphics, double distance, unsigned phase) {
    namespace detail = engine::terrainDetail;
    const bool foreground = distance < 8;
    const double scale = distance / 256;
    const double height = 2 + phase * 0.25 * scale;
    ControlPoints strip, wall;
    addBox(strip, {2 - 16 * scale, distance, height - 0.3 * scale},
           {2 + 16 * scale, distance + scale, height + 0.3 * scale});
    addBox(wall, {2, 8, 1.5}, {3, 8.25, 2.5});
    if (!foreground) {
        // The true plane lies just ahead of its own voxel face. Side light
        // distinguishes those two representations even under the same crop.
        for (auto& point : wall) {
            for (auto& corner : point.extent.cornersMeters) {
                corner.coordinateY -= (corner.coordinateX - 2) / 16;
            }
        }
    }
    engine::test::voxelControl::assignIron(strip, 2700);
    engine::test::voxelControl::assignIron(wall, 1800);
    wall.append_range(strip);
    const auto revision = phase + 1;
    const auto matter = checked(world::makeMatterView(wall, revision, {{{-16, 0, -16}, {16, 16, 16}}, 1024, 4096}));
    const auto coverage =
        checked(buildCoverage({{517, revision, simulation::time::deepTimeBoundary(revision, 128).value()},
                               matter,
                               engine::test::voxelControl::ironColumn(matter)}));
    auto view = side(coverage, {2, 0, 2});
    view.tangentHalfVertical = drawable.heightPixels / 512.;
    const auto frame = nativeFrame(coverage.source, {{12, 60, 10}, {26, 70, 24}});
    const auto selection = checked(detail::selectDetail(coverage, view));
    const std::array tiles{
        std::make_shared<const detail::SurfaceTile>(checked(detail::buildSurfaceTile(coverage, {0, 64, 0})))};
    const auto packed =
        checked(render::prepareFlightTerrain(coverage, selection.visibleRegions, nullptr, nullptr, tiles));
    require(packed->pages.size() == 1 && !packed->pages[0].appearance->pageFaces.empty(), "missing compact wall");
    const render::VoxelLighting illumination{foreground ? 0. : 240000., {-1, 0, 0}, 10000};
    const auto exterior = renderImage(graphics, view, *prepare(coverage), illumination);
    const auto native =
        renderImage(graphics, view, *checked(render::prepareFlightTerrain(coverage, {}, &frame)), illumination);
    const auto image = renderImage(graphics, view, *packed, illumination);
    requireSameImage(image, renderImage(graphics, view, *prepare(coverage, &frame), illumination));
    constexpr int center = drawable.leftPixels + drawable.widthPixels / 2;
    constexpr int row = drawable.topPixels + drawable.heightPixels / 2;
    int distinct = 0;
    for (int column = center - 15; column < center + 15; ++column) {
        for (int line = row - 2; line <= row + 1; ++line) {
            const auto refined = pixel(exterior, column, line);
            const auto voxel = pixel(native, column, line);
            const auto color = pixel(image, column, line);
            if (column < center || foreground) {
                // A stored native background is rounded to UNORM before linear averaging.
                requireSameColor(color, refined, 1, "strip interrupted at a native wall");
            } else {
                requireSameColor(color, voxel, 0, "strip or smooth surface replaced the wall");
            }
            if (column >= center && line == row - 1) {
                distinct += refined != voxel;
            }
        }
    }
    require(distinct > 0, "strip control did not distinguish native detail");
    std::printf("[flight-terrain] strip at %.1f m phase %u | %d distinct columns | compact and full match\n", distance,
                phase, distinct);
}
} // namespace

void checkCrossings(GraphicsDevice& graphics) {
    checkCorner(graphics);
    checkReentry(graphics);
    checkStrip(graphics, 4, 0);
    checkStrip(graphics, 4, 1);
    checkStrip(graphics, 12, 2);
}
} // namespace derivean::application::test::flightTerrain
