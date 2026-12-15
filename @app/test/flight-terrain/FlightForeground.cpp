#include "flight-terrain/FlightControls.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/schema/LocalTerrainFrame.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <cstdio>
#include <numbers>

namespace derivean::application::test::flightTerrain {
namespace {
namespace grid = engine::voxelGrid;
namespace collision = engine::voxelCollision;
namespace streaming = engine::voxelStream;

streaming::Frame foregroundFrame(const streaming::Source& source, double sign) {
    const grid::VoxelBox box{*grid::voxelIndexAt({-0.25, sign > 0 ? 0.75 : -2.25, 6371000.75}),
                             *grid::voxelIndexAt({0.375, sign > 0 ? 2.25 : -0.75, 6371001.375})};
    return nativeFrame(source, box);
}

void behind(GraphicsDevice& graphics, double foreground, double sign, bool inside = false, double rearEntry = 2) {
    // A real, detached 1/32 m sheet occupies only a quarter of its voxel.
    // The colder rear slab is visible in S09b. Identify each layer by its own S04 emission.
    ControlPoints front, rear;
    const auto slab = [sign](ControlPoints& points, double lower, double upper) {
        addBox(points, {-1, sign > 0 ? lower : -upper, 6370999}, {1, sign > 0 ? upper : -lower, 6371002});
    };
    slab(front, foreground, foreground + 0.03125);
    slab(rear, rearEntry, 3);
    auto source = makeSource(front, 1, 2700);
    engine::test::voxelControl::assignIron(front, 2700);
    engine::test::voxelControl::assignIron(rear, 1800);
    front.append_range(rear);
    source.matter = checked(world::makeMatterView(front, 1, source.matter->layout));
    source.material = engine::test::voxelControl::ironColumn(source.matter);
    const auto coverage = checked(buildCoverage(source));
    const double origin = inside ? foreground + 0.00390625 : 0;
    const auto view = checked(engine::camera::projectFlight(
        {{0.0625, sign * origin, 6371001.0625}, {sign, 0, 0}, {0, 0, 1}, 0, 1024}, source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    require(physical.crossings.size() == (inside ? 3 : 4), "missing detached foreground in S01");
    const auto first = physical.crossings.front().distanceMeters;
    if (inside) {
        requireNear(first, foreground + 0.03125 - origin - view.nearMeters, 1e-10, "foreground exit from inside (m)");
        requireNear(physical.crossings[1].distanceMeters, rearEntry - origin - view.nearMeters, 1e-10,
                    "rear entry (m)");
    } else {
        requireNear(first, foreground - view.nearMeters, 1e-10, "foreground entry (m)");
        requireNear(physical.crossings[1].distanceMeters, first + 0.03125, 1e-10, "foreground exit (m)");
    }

    const auto frame = foregroundFrame(source, sign);
    const auto contact = frame.collision->castRay(ray.originMeters, {0.0625, sign * 2.25, 6371001.0625});
    require(contact.contact && contact.contact->voxel.coordinateY == (sign > 0 ? 16 : -17),
            "expected the rear native wall");
    const double nativeDistance = contact.contact->distanceMeters;
    requireNear(nativeDistance, 2 - origin - view.nearMeters, 1e-6, "rear native contact (m)");

    const render::VoxelLighting emission{0, {0, -1, 0}, 10000};
    const auto exterior = prepare(coverage);
    const auto combined = prepare(coverage, &frame);
    const auto native = checked(render::prepareFlightTerrain(coverage, {}, &frame));
    const auto exact = pixel(renderImage(graphics, view, *exterior, emission), 544, 362);
    const auto cold = pixel(renderImage(graphics, view, *native, emission), 544, 362);
    const auto actual = pixel(renderImage(graphics, view, *combined, emission), 544, 362);
    if (sign > 0 && inside) {
        measureDepth(graphics, view, 544, 362);
    }
    std::printf("[flight-terrain] separated foreground | S01 %.6f m Jolt %.6f m | front red %d rear %d composite %d\n",
                first, nativeDistance, exact[0], cold[0], actual[0]);
    require(exact[0] > cold[0] && cold[0] > 0, "missing distinct optical controls");
    requireSameColor(actual, exact, 0, "a voxel behind a separate S01 sheet must remain hidden");
    checkSelection(frame, view, false);
}

enum class Aperture { closed, firstWall, open };

void diagonal(GraphicsDevice& graphics, Aperture aperture) {
    // All three rays hit the same -Y native wall. The two closed cases also have
    // identical S01 crossing distances, but only one voxel belongs to the front.
    ControlPoints front, rear;
    const auto sheet = [&](double left, double right, double bottom, double top) {
        addBox(front, {left, 2.03125, bottom}, {right, 2.046875, top});
    };
    if (aperture == Aperture::firstWall) {
        addBox(front, {-1, 2.03125, 6370999}, {0.03125, 3, 6371002});
        addBox(rear, {0.03515625, 2.0546875, 6370999}, {0.0546875, 3, 6371002});
    } else {
        if (aperture == Aperture::closed) {
            sheet(0.0078125, 1, 6370999, 6371002);
        } else {
            sheet(0.0078125, 0.01171875, 6370999, 6371002);
            sheet(0.046875, 1, 6370999, 6371002);
            sheet(0.01171875, 0.046875, 6370999, 6371001);
            sheet(0.01171875, 0.046875, 6371001.125, 6371002);
        }
        addBox(rear, {-1, 2.0546875, 6370999}, {0.0546875, 3, 6371002});
    }
    auto source = makeSource(front, 1, 2700);
    engine::test::voxelControl::assignIron(front, 2700);
    engine::test::voxelControl::assignIron(rear, 1800);
    front.append_range(rear);
    source.matter = checked(world::makeMatterView(front, 1, source.matter->layout));
    source.material = engine::test::voxelControl::ironColumn(source.matter);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = foregroundFrame(source, 1);
    constexpr double axis = std::numbers::sqrt2 / 2;
    const auto view = checked(engine::camera::projectFlight(
        {{-2.015625, 0, 6371001.0625}, {axis, -axis, 0}, {0, 0, 1}, 0, 1024}, source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    const auto contact = frame.collision->castRay(ray.originMeters, {0.234375, 2.25, 6371001.0625});
    require(contact.contact && contact.contact->voxel == grid::VoxelIndex{-1, 16, 50968008} &&
                contact.contact->face == grid::VoxelFace::negativeY,
            "missing diagonal contact");
    requireNear(contact.contact->distanceMeters, 2 * std::numbers::sqrt2 - view.nearMeters, 1e-6,
                "diagonal native wall (m)");
    require(physical.crossings.size() == (aperture == Aperture::open ? 2 : 4), "wrong number of diagonal crossings");
    const auto& first = physical.crossings.front();
    requireNear(first.distanceMeters,
                (aperture == Aperture::open ? 2.0546875 : 2.03125) * std::numbers::sqrt2 - view.nearMeters, 1e-9,
                "diagonal S01 wall (m)");
    const auto& geometry = *frame.regions.front().product->geometry;
    const auto* voxel = grid::findVoxel(geometry, contact.contact->voxel);
    require(voxel != nullptr, "no source cell for diagonal contact");
    const auto selected =
        checked(render::selectVoxelMaterial(grid::exposedContributions(geometry, *voxel), *source.material));
    const bool visible = aperture != Aperture::closed;
    require(selected && (selected->sourcePoint == first.point) == visible, "unexpected diagonal wall owner");
    const render::VoxelLighting illumination{200000, {0, -1, 0}, 10000, 0, true};
    const auto sample = [&](const auto& terrain) {
        return pixel(renderImage(graphics, view, *terrain, illumination), 544, 362);
    };
    const auto coarse = sample(prepare(coverage));
    const auto native = sample(checked(render::prepareFlightTerrain(coverage, {}, &frame)));
    const auto actual = sample(prepare(coverage, &frame));
    std::printf("[flight-terrain] diagonal | first %u native %u | red coarse %d native %d combined %d\n", first.point,
                selected->sourcePoint, coarse[0], native[0], actual[0]);
    require(coarse != native, "diagonal control requires distinct receiver lighting");
    requireSameColor(actual, visible ? native : coarse, 0, "diagonal physical owner mismatch");
    checkSelection(frame, view, visible);
}

void displacement(GraphicsDevice& graphics, bool inside, bool thin = false) {
    ControlPoints points;
    const double first = inside ? 0 : 1.953125;
    const double last = inside ? 2.078125 : thin ? 2.125 : 3;
    addBox(points, {-1, first, 6370999}, {1, last, 6371002});
    const auto source = makeSource(points, 1, 1800);
    const auto coverage = checked(buildCoverage(source));
    const auto frame = foregroundFrame(source, 1);
    const auto view = checked(engine::camera::projectFlight({{0.0625, 1, 6371001.0625}, {1, 0, 0}, {0, 0, 1}, 0, 1024},
                                                            source.revision, {0, 0, 1089, 725}));
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto physical = checked(world::readSurfaceRay(source.matter, ray.originMeters, ray.direction));
    const auto nativeContact = frame.collision->castRay(ray.originMeters, {0.0625, 2.25, 6371001.0625});
    require(!physical.crossings.empty() && nativeContact.contact, "missing displaced native interface");
    requireNear(nativeContact.contact->distanceMeters - physical.crossings.front().distanceMeters, 0.046875, 1e-6,
                "displaced first wall (m)");
    // The local receiver is in shadow. Direct reflection distinguishes the fallback from the displaced voxel.
    const render::VoxelLighting lightAtFace{200000, {0, inside ? 1. : -1., 0}, 10000, 0, true};
    const auto sample = [&](const auto& terrain) {
        return pixel(renderImage(graphics, view, *terrain, lightAtFace), 544, 362);
    };
    const auto actual = sample(prepare(coverage, &frame));
    const auto reference = sample(checked(render::prepareFlightTerrain(coverage, {}, &frame)));
    const auto visible = sample(prepare(coverage));
    require(visible != reference, "displaced control responses must differ");
    const auto& geometry = *frame.regions.front().product->geometry;
    const auto* voxel = grid::findVoxel(geometry, nativeContact.contact->voxel);
    require(!thin || voxel->volumeContributionCount == 3, "the connected control must span three tetrahedra");
    std::printf("[flight-terrain] displaced | inside %d thin %d | owner %u | contributions %zu | red coarse %d native "
                "%d combined %d\n",
                inside, thin, physical.crossings.front().point, voxel->volumeContributionCount, visible[0],
                reference[0], actual[0]);
    requireSameColor(actual, reference, 0, "valid displaced first wall must survive");
    checkSelection(frame, view, true);
    std::printf("[flight-terrain] accepted first wall | inside %d | shift 0.046875 m | red %d\n", inside, actual[0]);
}
} // namespace

streaming::Frame nativeFrame(const streaming::Source& source, grid::VoxelBox box) {
    auto product = std::make_shared<streaming::RegionProduct>();
    product->geometry = checked(grid::buildGeometry(source.matter, box));
    streaming::Frame frame{};
    frame.source = source;
    frame.regions.push_back({{}, streaming::RegionStatus::ready, product, {}});
    frame.collision = checked(
        collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), std::array{product->geometry}, box.lower));
    return frame;
}

void checkSelection(const streaming::Frame& frame, const FlightView& view, bool visible, bool hasCrossing) {
    const auto& source = frame.source;
    using Sample = engine::seededPlanet::Store::Sample;
    LocalTerrainFrame local{};
    local.snapshot = std::make_shared<const engine::planetRun::Snapshot>(
        view.revision.runIdentity, std::make_shared<const Sample>(Sample{source.matter, view.revision.time, {}}),
        engine::planetRun::MaterialColumn::States(source.material->begin(), source.material->end()),
        simulation::gravity::GravityMechanics{}, std::vector<std::size_t>(source.material->size()),
        world::SurfaceReference{});
    local.flight = view;
    const auto ray = checked(engine::camera::pixelRay(view, 544, 362));
    const auto coarse = readLocalTerrainRay(local, ray);
    require(coarse.matter && hasCrossing == !coarse.matter->crossings.empty() && !coarse.selection.contact &&
                coarse.selection.status == collision::CollisionStatus::unavailable,
            "coarse exterior supplied a native pick");
    local.terrain = std::make_shared<const streaming::Frame>(frame);
    const auto combined = readLocalTerrainRay(local, ray);
    require(combined.collision.contact && combined.selection.contact.has_value() == visible,
            "CPU selection differs from the authored first interface");
}

void checkConnected(GraphicsDevice& graphics) {
    displacement(graphics, false, true);
}

void checkDiagonal(GraphicsDevice& graphics) {
    for (const auto aperture : {Aperture::firstWall, Aperture::open, Aperture::closed}) {
        diagonal(graphics, aperture);
    }
}

void checkForeground(GraphicsDevice& graphics) {
    for (const double sign : {1., -1.}) {
        behind(graphics, 1., sign);
        behind(graphics, 1.875, sign);
        behind(graphics, 1.875, sign, true);
    }
    displacement(graphics, false);
    displacement(graphics, true);
    for (const double sign : {1., -1.}) {
        behind(graphics, 1.875, sign, true, 2.03125);
    }
}
} // namespace derivean::application::test::flightTerrain
