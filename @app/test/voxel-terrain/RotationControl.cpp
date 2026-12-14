#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/GeometryEvidence.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cstdio>
#include <format>
#include <numbers>
#include <stdexcept>
#include <string_view>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace collision = engine::voxelCollision;
namespace control = engine::test::voxelControl;
namespace grid = engine::voxelGrid;
namespace view = engine::voxelView;
using world::Vector3Double;

constexpr double angularSpeedRadiansPerSecond = 2;
constexpr double spanMeters = 2.5;
constexpr double collisionToleranceMeters = 2e-6;

control::ControlPoints boxAtRest() {
    // Half-scale S09d box with a uniform S04 iron state for the optical path.
    control::ControlPoints points;
    simulation::test::appendLayer(
        points, -1, 2,
        [](double) {
            return -0.25;
        },
        [](double) {
            return 0.25;
        },
        [](world::MaterialVolume extent) {
            for (auto& corner : extent.cornersMeters) {
                corner.coordinateY -= 0.5;
            }
            return control::uniformMatter(extent, 0);
        });
    return assignMaterial(std::move(points));
}

world::MatterView commitRotation(control::ControlPoints points) {
    // The independently prescribed rigid velocity v = ω × r is affine at this uniform density.
    for (auto& point : points) {
        const auto center = world::volumeCentroid(point.extent);
        const double mass = point.components.front().kilograms;
        const double momentumSlope =
            mass / world::materialVolumeCubicMeters(point.extent) * angularSpeedRadiansPerSecond;
        point.momentumKilogramMetersPerSecond =
            world::scaleVector({-center.coordinateY, center.coordinateX, 0}, mass * angularSpeedRadiansPerSecond);
        using Quantity = world::MaterialFieldQuantity;
        point.fieldGradients = {{Quantity::momentumX, 0, {0, -momentumSlope, 0}},
                                {Quantity::momentumY, 0, {momentumSlope, 0, 0}}};
    }
    return control::commit(std::move(points));
}

void checkPrescribedRotation(const world::MatterView& matter) {
    const world::SpaceBox wholeBox{{-1, -0.5, -0.25}, {1, 0.5, 0.25}};
    const auto volume = checked(world::readVolume(matter, wholeBox, world::Vector3Double{}));
    require(volume.angularMomentum.has_value(), "rotation read has no angular momentum");
    const double mass = world::totalMassKilograms(volume);
    require(mass > 0, "rotation box has no material");
    requireNear(volume.occupiedCubicMeters, 1, 1e-12, "rotation box volume (m³)");
    const double expectedAngularMomentum = mass * (2 * 2 + 1 * 1) / 12 * angularSpeedRadiansPerSecond;
    const double actualAngularMomentum = volume.angularMomentum->kilogramMetersSquaredPerSecond.coordinateZ;
    // S09d's relative balance budget for a well-conditioned box integral.
    requireNear(actualAngularMomentum, expectedAngularMomentum, expectedAngularMomentum * 1e-10,
                "rotation axial angular momentum (kg·m²/s)");
    requireNear(world::computeVectorLength(volume.momentumKilogramMetersPerSecond), 0,
                mass * angularSpeedRadiansPerSecond * 1e-10, "rotation symmetric linear momentum (kg·m/s)");
    for (const double horizontalMeters : {-0.5, 0.5}) {
        const auto point = checked(world::readPosition(matter, {horizontalMeters, 0.125, 0.03125}));
        require(point.sample && point.sample->velocityMetersPerSecond, "rotation point has no resolved velocity");
        const Vector3Double expectedVelocity{-0.25, horizontalMeters * angularSpeedRadiansPerSecond, 0};
        requireNear(world::computeVectorLength(
                        world::subtractVectors(*point.sample->velocityMetersPerSecond, expectedVelocity)),
                    0, 1e-12, "rotation point velocity (m/s)");
    }
    std::printf(
        "[voxel-terrain] rotation | 2 rad/s | velocities Y = −1 and +1 m/s | axial angular momentum %.9f kg·m²/s\n",
        actualAngularMomentum);
}

void checkRotationPublicationLimit(const world::MatterView& rotating) {
    try {
        static_cast<void>(readMaterial(rotating));
    } catch (const std::invalid_argument& rejection) {
        require(std::string_view(rejection.what()).contains("S08 inventory requires homogeneous matter at rest"),
                rejection.what());
        std::printf("[voxel-terrain] prescribed moving state | publication rejected | %s\n", rejection.what());
        return;
    }
    require(false, "the production material column unexpectedly admitted the moving control");
}

void checkRotatedView(const world::MatterView& matter, const collision::CollisionSnapshot& shapes, const Image& image,
                      const view::Projection& projection, int quarterTurns) {
    const double halfWidthMeters = quarterTurns == 0 ? 1 : 0.5;
    const auto background = pixel(image, 0, 0);
    const int row = viewport.y + viewport.h / 2;
    int firstColumn = viewport.x;
    int afterLastColumn = viewport.x + viewport.w;
    while (firstColumn < afterLastColumn && pixel(image, firstColumn, row) == background) {
        ++firstColumn;
    }
    require(firstColumn < afterLastColumn, "rotation box is missing from the GPU image");
    while (pixel(image, afterLastColumn - 1, row) == background) {
        --afterLastColumn;
    }
    const auto center = world::addVectors({0, 0, 0.0625}, world::scaleVector(projection.towardCamera, 0.0625));
    for (const int side : {-1, 1}) {
        constexpr double rayStartMeters = spanMeters / 2;
        const auto outward = world::scaleVector(projection.right, side);
        const auto start = world::addVectors(center, world::scaleVector(outward, rayStartMeters));
        const auto physical = checked(world::readSurfaceRay(matter, start, world::scaleVector(outward, -1)));
        const auto hit = shapes.castRay(start, center);
        require(!physical.crossings.empty() && physical.crossings.front().entering,
                "rotation physical edge is missing");
        require(hit.status == collision::CollisionStatus::hit && hit.contact && !hit.contact->hasVerifiedSupport,
                "rotation voxel edge is missing from Jolt");
        const double physicalEdgeMeters = rayStartMeters - physical.crossings.front().distanceMeters;
        const double collisionEdgeMeters = rayStartMeters - hit.contact->distanceMeters;
        const int edgeColumn = side < 0 ? firstColumn : afterLastColumn;
        const double imageEdgeMeters = side * ((edgeColumn - viewport.x) * projection.metersPerPixel - spanMeters / 2);
        const auto label = std::format("rotation {}° edge {}", quarterTurns * 90, side);
        requireNear(physicalEdgeMeters, halfWidthMeters, 1e-12, label + " physical−analytic (m)");
        requireNear(collisionEdgeMeters, halfWidthMeters, collisionToleranceMeters, label + " Jolt−voxel (m)");
        requireNear(imageEdgeMeters, collisionEdgeMeters, projection.metersPerPixel + collisionToleranceMeters,
                    label + " GPU−Jolt (m)");
        std::printf("[voxel-terrain] %s | analytic and voxel radius %.6f m | physical−analytic %+.9f m | "
                    "Jolt−voxel %+.9f m | GPU−Jolt %+.9f m\n",
                    label.c_str(), halfWidthMeters, physicalEdgeMeters - halfWidthMeters,
                    collisionEdgeMeters - halfWidthMeters, imageEdgeMeters - collisionEdgeMeters);
    }
}
} // namespace

void checkRotation(render::device::GraphicsDevice& graphics) {
    const auto points = boxAtRest();
    const auto rotating = commitRotation(points);
    checkPrescribedRotation(rotating);
    checkRotationPublicationLimit(rotating);

    const auto material = readMaterial(control::commit(points));
    const std::array regions{checked(grid::buildGeometry(material.matter, {{-8, -4, -2}, {8, 4, 2}}))};
    require(regions.front()->voxels.size() == 16 * 8 * 4, "aligning the rotation box to the native grid lost matter");
    const auto shapes = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, {}));
    const auto terrain = checked(render::prepareVoxelTerrain(regions, *material.column));
    const auto initial = checked(view::makeView({0, 0, 0.0625}, {0, 0, 1}));
    const auto framing = checked(view::zoom(initial, initial.spanMeters / spanMeters));
    for (const int quarterTurns : {0, 1}) {
        const auto camera =
            checked(view::orbit(framing, quarterTurns * std::numbers::pi / 2, -initial.elevationRadians));
        const auto projection = checked(view::project(camera, viewport.w, viewport.h));
        const auto image = draw(graphics, terrain, projection, {600000, projection.towardCamera});
        checkRotatedView(material.matter, *shapes, image, projection, quarterTurns);
        saveImage(image, quarterTurns == 0 ? "rotation-front" : "rotation-quarter-turn", graphics);
    }
}

} // namespace derivean::application::test::voxelTerrain
