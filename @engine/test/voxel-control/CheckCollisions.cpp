#include "CheckVoxelControls.hpp"
#include "IronMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <cstdio>

namespace derivean::engine::test::voxelControl {
namespace {
using namespace voxelGrid;
using namespace voxelCollision;
using planetChecks::checked;
using world::Vector3Double;
using Library = std::shared_ptr<const jolt::JoltLibrary>;

// Float collision arithmetic is relative to an origin within four metres of each control.
constexpr double collisionToleranceMeters = 4e-6;

CollisionContact hit(const CollisionReading& reading, std::string_view description) {
    require(
        reading.status == CollisionStatus::hit && reading.contact,
        std::format("{} returned collision status {}, expected a hit", description, static_cast<int>(reading.status)));
    return *reading.contact;
}

std::vector<VoxelIndex> verifiedSupport(std::span<const GeometryView> regions) {
    std::vector<VoxelIndex> support;
    for (const auto& region : regions) {
        for (const auto& voxel : region->voxels) {
            support.push_back(voxel.index);
        }
    }
    return support;
}

void checkSlope(const Library& library, Vector3Double translation, bool split) {
    const auto matter = commit(slope(), translation);
    const auto corner = *voxelIndexAt(translation);
    const VoxelIndex upper{corner.coordinateX + 8, corner.coordinateY + 8, corner.coordinateZ + 8};
    std::vector<GeometryView> regions;
    if (split) {
        // The translated prism straddles the native two-metre boundary (X = 0).
        regions.push_back(checked(buildGeometry(matter, {corner, {0, upper.coordinateY, upper.coordinateZ}})));
        regions.push_back(checked(buildGeometry(matter, {{0, corner.coordinateY, corner.coordinateZ}, upper})));
    } else {
        regions.push_back(checked(buildGeometry(matter, {corner, upper})));
    }
    const auto support = verifiedSupport(regions);
    for (const auto originOffset : {0, 24}) {
        const auto collision = checked(CollisionSnapshot::build(
            library, regions,
            {corner.coordinateX - originOffset, corner.coordinateY + originOffset, corner.coordinateZ - originOffset},
            support));
        double previousHeight = 0;
        for (std::int64_t column = 0; column < 8; ++column) {
            const double expectedHeight = (2 * column + 1) / 16.0;
            const auto start = world::addVectors(translation, {expectedHeight, 0.5, 1.5});
            const auto end = world::addVectors(translation, {expectedHeight, 0.5, -0.5});
            const auto physical = checked(world::readSurfaceRay(matter, start, {0, 0, -1}));
            require(!physical.crossings.empty() && physical.crossings.front().entering, "slope S01 entry is missing");
            const double physicalHeight =
                physical.crossings.front().positionMeters.coordinateZ - translation.coordinateZ;
            compare(physicalHeight, expectedHeight, "slope S01 height obtained at z = x [m]", 1e-12);

            const Voxel* top = nullptr;
            for (std::int64_t layer = 7; layer >= 0 && !top; --layer) {
                const VoxelIndex index{corner.coordinateX + column, corner.coordinateY + 4, corner.coordinateZ + layer};
                const auto& region = regions.at(split && index.coordinateX >= 0 ? 1 : 0);
                if (const auto* voxel = findVoxel(*region, index); voxel && hasFace(*voxel, VoxelFace::positiveZ)) {
                    top = voxel;
                }
            }
            require(top, std::format("slope column {} has no visible native top", column));
            const double visibleHeight = (top->index.coordinateZ - corner.coordinateZ + 1) / 8.0;
            compare(visibleHeight, physicalHeight, std::format("slope column {} voxel approximation [m]", column),
                    0.125);
            if (column > 0) {
                compare(visibleHeight - previousHeight, 0.125, "rise between adjacent native steps [m]");
            }
            previousHeight = visibleHeight;

            const auto matterHit = hit(collision->castRay(start, end), "slope material ray");
            const auto supportHit =
                hit(collision->castRay(start, end, CollisionSurface::verifiedSupport), "slope support ray");
            const double collisionHeight = supportHit.positionMeters.coordinateZ - translation.coordinateZ;
            // Y = 0.5 lies exactly on a voxel edge. Either bordering quad represents this same top.
            const auto touchesTop = [&](VoxelIndex index) {
                return index.coordinateX == top->index.coordinateX && index.coordinateZ == top->index.coordinateZ &&
                       (index.coordinateY == top->index.coordinateY || index.coordinateY + 1 == top->index.coordinateY);
            };
            require(touchesTop(matterHit.voxel) && touchesTop(supportHit.voxel) &&
                        matterHit.face == VoxelFace::positiveZ && supportHit.face == VoxelFace::positiveZ &&
                        supportHit.hasVerifiedSupport,
                    std::format("slope column {} collision did not identify the same exposed top", column));
            compare(matterHit.positionMeters.coordinateZ - translation.coordinateZ, visibleHeight,
                    "matter-boundary ray versus exposed quad [m]", collisionToleranceMeters);
            compare(collisionHeight, visibleHeight, "support ray versus exposed quad [m]", collisionToleranceMeters);
            std::printf("S09b slope | split %s | origin shift %g m | x %.4f m | S01 %.9f m | quad %.9f m | Jolt %.9f m "
                        "| error %.9f m | Jolt-quad %.9f m\n",
                        split ? "yes" : "no", originOffset / 8.0, expectedHeight, physicalHeight, visibleHeight,
                        collisionHeight, visibleHeight - physicalHeight, collisionHeight - visibleHeight);
        }
        constexpr double stepPosition = 3.0 / 8;
        constexpr double stepHeight = 7.0 / 16;
        const auto start = world::addVectors(translation, {stepPosition - 0.0625, 0.5625, stepHeight});
        const auto end = world::addVectors(translation, {stepPosition + 0.125, 0.5625, stepHeight});
        const auto step = hit(collision->castRay(start, end), "slope's vertical step");
        require(step.face == VoxelFace::negativeX &&
                    step.voxel == VoxelIndex{corner.coordinateX + 3, corner.coordinateY + 4, corner.coordinateZ + 3},
                "the vertical step must be the exposed −X face of the higher native voxel");
        compare(step.positionMeters.coordinateX, translation.coordinateX + stepPosition, "vertical step X [m]",
                collisionToleranceMeters);
    }
}

void checkPassage(const Library& library, const double offsetMeters) {
    const auto matter = commit(separatedLayers(), {0, 0, offsetMeters});
    const auto offset = static_cast<std::int64_t>(8 * offsetMeters);
    const std::array regions{checked(buildGeometry(matter, {{-8, -4, offset - 6}, {16, 12, offset + 14}}))};
    const auto support = verifiedSupport(regions);
    require(support.size() == 256, "the two quarter-metre layers must occupy two native voxels each in Z");
    const auto collision = checked(CollisionSnapshot::build(library, regions, {0, 0, offset}, support));
    const Vector3Double gapCenter{0.5, 0.5, offsetMeters + 0.5};
    for (const double sign : {-1, 1}) {
        const Vector3Double direction{0, 0, sign};
        const auto physical = checked(world::readSurfaceRay(matter, gapCenter, direction));
        require(!physical.crossings.empty(), "expected a physical crossing from the middle of the gap");
        compare(physical.crossings.front().distanceMeters, 0.25, "S01 gap crossing [m]", 1e-13);
        const auto end = world::addVectors(gapCenter, world::scaleVector(direction, 0.375));
        const auto contact =
            hit(collision->castRay(gapCenter, end, CollisionSurface::verifiedSupport), "gap support ray");
        require(contact.face == (sign < 0 ? VoxelFace::positiveZ : VoxelFace::negativeZ), "gap ray hit the wrong face");
        compare(contact.distanceMeters, 0.25, "Jolt gap crossing [m]", collisionToleranceMeters);
    }

    const Vector3Double start{-0.5, gapCenter.coordinateY, gapCenter.coordinateZ};
    const Vector3Double end{1.5, gapCenter.coordinateY, gapCenter.coordinateZ};
    constexpr double blockedRadiusMeters = 0.3;
    const auto clears = collision->castSupportSphere(start, end, 0.2);
    require(clears.status == CollisionStatus::clear && !clears.contact, "a 0.2 m sphere must clear the 0.5 m opening");
    const auto blocked = hit(collision->castSupportSphere(start, end, blockedRadiusMeters),
                             "sphere of radius 0.3 m through a 0.5 m gap");
    require(blocked.hasVerifiedSupport, "the sphere must hit a supported lip of the opening");
    // At first contact the center and lip form a right triangle of hypotenuse 0.3 m and vertical leg 0.25 m.
    // Jolt's 21-bit vertex codec has a <0.5 µm step across this metre-wide mesh. Allow 4 µm for
    // the amplified coordinate error at the lip and float sweep roundoff (Jolt 5.7.0 in docs/credits.md).
    const double expectedTravelMeters = 0.5 - std::sqrt(blockedRadiusMeters * blockedRadiusMeters - 0.25 * 0.25);
    compare(blocked.distanceMeters, expectedTravelMeters, "first sphere contact with the supported lip [m]",
            collisionToleranceMeters);
    std::printf("S09b passage | z offset %g m | gap 0.5 m | rays 0.25 m | radius 0.2 m clears | radius 0.3 m hits "
                "after %.9f m\n",
                offsetMeters, blocked.distanceMeters);
}

void checkLiquid(const Library& library) {
    auto points = separatedLayers();
    assignIron(points, 3000);
    const auto matter = commit(std::move(points));
    const std::array regions{checked(buildGeometry(matter, {{-2, -2, -2}, {10, 10, 30}}))};
    const auto collision = checked(CollisionSnapshot::build(library, regions, {}));
    auto view = checked(voxelView::makeView({0.5625, 0.5625, 1}, {0, 0, 1}));
    view.elevationRadians = std::numbers::pi / 2;
    const auto projection = checked(voxelView::project(view, 501, 501));
    const auto selection = voxelView::pick(checked(voxelView::pixelRay(projection, 250, 250)), collision.get());
    const auto picked = hit(selection.matter, "pixel pick of a liquid voxel");
    require(picked.voxel == VoxelIndex{4, 4, 7} && picked.face == VoxelFace::positiveZ && !picked.hasVerifiedSupport,
            "liquid pixel must identify the exposed voxel without support");
    const auto upper = world::Vector3Double{0.5625, 0.5625, 1.125};
    const auto lower = world::Vector3Double{0.5625, 0.5625, 0.875};
    require(collision->castRay(upper, lower, CollisionSurface::verifiedSupport).status == CollisionStatus::clear,
            "a verified-support ray must clear the liquid voxel");
    const auto physical = checked(world::readPosition(matter, lower));
    require(physical.material.has_value(), "liquid control S01 point no longer contains matter");
    const auto recovered = recoverIron(*physical.fields, physical.material->point);
    require(recovered.components.front().solidMassKilograms == 0, "picked point must remain liquid in S04");
}

void checkGrazingRay(const Library& library) {
    ControlPoints points;
    for (const auto corner : {Vector3Double{}, Vector3Double{0.75, 0.375, 0.375}}) {
        simulation::test::appendLayer(
            points, 0, 1,
            [](double) {
                return 0.;
            },
            [](double) {
                return 1.;
            },
            [corner](world::MaterialVolume extent) {
                for (auto& vertex : extent.cornersMeters) {
                    vertex = world::addVectors(corner, world::scaleVector(vertex, 0.125));
                }
                return uniformMatter(extent, 0);
            });
    }
    const auto matter = commit(std::move(points));
    const std::array regions{checked(buildGeometry(matter, {{-8, -8, -8}, {8, 8, 8}}))};
    require(regions.front()->voxels.size() == 2, "grazing ray control must contain two separate native voxels");
    const auto collision = checked(CollisionSnapshot::build(library, regions, {}));
    // The line reaches the +X plane below the square. It enters the first voxel through −Y.
    constexpr Vector3Double start{0.12500001, -0.05, 0.0625};
    constexpr Vector3Double end{0.12499994, 0.2, 0.0625};
    const auto contact = hit(collision->castRay(start, end), "grazing ray from (0.12500001, −0.05, 0.0625) m");
    compare(contact.positionMeters.coordinateY, 0, "grazing ray first boundary Y [m]", 1e-14);
    compare(contact.positionMeters.coordinateX, 0.124999996, "grazing ray first boundary X [m]", 1e-14);
    require(contact.voxel == VoxelIndex{} && contact.face == VoxelFace::negativeY,
            "grazing ray must identify the finite −Y face of voxel (0, 0, 0)");
}
} // namespace

void checkCollisions() {
    const auto library = acquireJoltLibrary();
    checkSlope(library, {}, false);
    checkSlope(library, {-0.5, 0, -3}, true);
    checkPassage(library, 0);
    checkPassage(library, -3);
    checkLiquid(library);
    checkGrazingRay(library);
    const auto matter = commit(separatedLayers(), {0, 0, -3});
    const std::array empty{checked(buildGeometry(matter, {{0, 0, -2}, {8, 8, 2}}))};
    const auto collision = checked(CollisionSnapshot::build(library, empty, {}));
    require(collision->castRay({0.5, 0.5, 0.125}, {0.5, 0.5, -0.125}).status == CollisionStatus::clear,
            "the height zero plane created a collision in known vacuum");
    require(collision->castRay({2, 2, 0.125}, {2, 2, -0.125}).status == CollisionStatus::unavailable,
            "an unbuilt region must not report a tested miss");
}
} // namespace derivean::engine::test::voxelControl
