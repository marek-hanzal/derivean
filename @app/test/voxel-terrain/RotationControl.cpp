#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/GeometryEvidence.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "seeded-replay/SameMaterial.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <format>
#include <span>
#include <stdexcept>
#include <string_view>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace collision = engine::voxelCollision;
namespace control = engine::test::voxelControl;
namespace thermal = simulation::thermal;
namespace grid = engine::voxelGrid;
namespace view = engine::voxelView;
using world::Vector3Double;

constexpr double angularSpeedRadiansPerSecond = 2;
constexpr double spanMeters = 2.5;
constexpr double collisionToleranceMeters = 2e-6;

control::ControlPoints rotationBox(int quarterTurns) {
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
        [quarterTurns](world::MaterialVolume extent) {
            for (auto& corner : extent.cornersMeters) {
                corner.coordinateY -= 0.5;
                if (quarterTurns == 1) {
                    corner = {-corner.coordinateY, corner.coordinateX, corner.coordinateZ};
                }
            }
            return control::uniformMatter(extent, 0);
        });
    return assignMaterial(std::move(points));
}

void prescribeRotation(control::ControlPoints& points) {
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
}

void checkPrescribedRotation(const world::MatterView& matter, int quarterTurns) {
    const world::SpaceBox wholeBox{{-1, -1, -0.25}, {1, 1, 0.25}};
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
    for (const double side : {-1, 1}) {
        const auto position =
            quarterTurns == 0 ? Vector3Double{side * 0.5, 0.125, 0.03125} : Vector3Double{-0.125, side * 0.5, 0.03125};
        const auto point = checked(world::readPosition(matter, position));
        require(point.sample && point.sample->velocityMetersPerSecond, "rotation point has no resolved velocity");
        const auto expectedVelocity =
            quarterTurns == 0 ? Vector3Double{-0.25, side, 0} : Vector3Double{-side, -0.25, 0};
        requireNear(world::computeVectorLength(
                        world::subtractVectors(*point.sample->velocityMetersPerSecond, expectedVelocity)),
                    0, 1e-12, "rotation point velocity (m/s)");
    }
    std::printf("[voxel-terrain] prescribed rotation %d° | 2 rad/s | axial angular momentum %.9f kg·m²/s\n",
                quarterTurns * 90, actualAngularMomentum);
}

void requireSameTerrain(const Terrain& first, const Terrain& second) {
    require(first->origin == second->origin &&
                std::ranges::equal(std::as_bytes(std::span(first->faces)), std::as_bytes(std::span(second->faces))),
            "rotation changed the prepared voxel faces at fixed geometry");
    require(first->materialTextureHeight == second->materialTextureHeight &&
                first->materialTexels == second->materialTexels,
            "rotation changed the voxel atlas at fixed thermodynamic state");
}

void checkReadingValidation(const control::ControlPoints& points, const thermal::ThermodynamicView& reading,
                            const thermal::PointLaws& laws) {
    require(!render::prepareVoxelTerrain({}, thermal::ThermodynamicView{}),
            "empty terrain accepted a missing S04 view");
    const auto incomplete =
        std::make_shared<const thermal::ThermodynamicReading>(reading->fields, thermal::BeforeTransfer{});
    require(!render::prepareVoxelTerrain({}, incomplete), "empty terrain accepted missing S04 states");
    const thermal::BeforeTransfer noStates{std::make_shared<const engine::planetRun::MaterialColumn::States>()};
    const auto shortReading = std::make_shared<const thermal::ThermodynamicReading>(reading->fields, noStates);
    require(!render::prepareVoxelTerrain({}, shortReading), "empty terrain accepted a truncated S04 column");

    const auto unrelated = control::commit(points);
    const std::array emptyRegion{checked(grid::buildGeometry(unrelated, {{16, 16, 16}, {17, 17, 17}}))};
    require(emptyRegion.front()->voxels.empty(), "expected a known empty region");
    require(!render::prepareVoxelTerrain(emptyRegion, reading),
            "vacuum terrain accepted another snapshot's S04 reading");
    require(checked(render::prepareVoxelTerrain({}, reading))->faces.empty(), "valid empty terrain grew faces");

    using Quantity = world::MaterialFieldQuantity;
    for (const auto quantity : {Quantity::componentMass, Quantity::internalEnergy}) {
        auto varied = points;
        auto& point = varied.back();
        const auto component = quantity == Quantity::componentMass ? point.components.front().component : 0U;
        point.fieldGradients.push_back({quantity, component, {1, 0, 0}});
        const auto matter = control::commit(std::move(varied));
        constexpr std::string_view reason = "uniform component and internal energy densities";
        const auto recovered = thermal::readThermodynamics(laws, matter->fields);
        require(!recovered && recovered.error().contains(reason), "S04 accepted a hidden thermodynamic gradient");

        // Keep the integrated stocks unchanged and try to relabel the valid states with nonuniform fields.
        try {
            static_cast<void>(engine::planetRun::MaterialColumn(matter->fields, *reading->states.value));
            require(false, "the production material column accepted a hidden thermodynamic gradient");
        } catch (const std::invalid_argument& rejection) {
            require(std::string_view(rejection.what()).contains(reason), rejection.what());
        }
        const auto unsupported = std::make_shared<const thermal::ThermodynamicReading>(matter->fields, reading->states);
        require(!thermal::stateAt(unsupported, matter->fields, 0), "S04 exposed a relabeled point");
        const auto result = render::prepareVoxelTerrain({}, unsupported);
        require(!result && result.error().contains(reason), "empty terrain accepted a hidden thermodynamic gradient");
        const auto geometry = checked(grid::buildGeometry(matter, {{-8, -4, -2}, {-7, -3, -1}}));
        require(geometry->voxels.size() == 1, "missing rotation corner voxel");
        const auto occupied = render::prepareVoxelTerrain(std::array{geometry}, unsupported);
        require(!occupied && occupied.error().contains(reason), "occupied terrain accepted a hidden gradient");
        const auto projected = render::projectVoxelMaterial(*geometry, geometry->voxels.front(), unsupported);
        require(!projected && projected.error().contains(reason), "voxel accepted a hidden thermodynamic gradient");
        std::printf("[voxel-terrain] rotating box | rejected hidden %s density gradient\n",
                    quantity == Quantity::componentMass ? "component mass" : "internal energy");
    }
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
        std::printf("[voxel-terrain] %s | analytic and voxel half-width %.6f m | physical−analytic %+.9f m | "
                    "Jolt−voxel %+.9f m | GPU−Jolt %+.9f m\n",
                    label.c_str(), halfWidthMeters, physicalEdgeMeters - halfWidthMeters,
                    collisionEdgeMeters - halfWidthMeters, imageEdgeMeters - collisionEdgeMeters);
    }
}
} // namespace

void checkRotation(render::device::GraphicsDevice& graphics) {
    const auto projection = controlProjection({0, 0, 0.0625}, spanMeters);
    const render::VoxelLighting light{600000, projection.towardCamera};
    const thermal::PointLaws laws{{simulation::thermodynamics::ironLaw()}};
    constexpr grid::VoxelBox box{{-8, -8, -2}, {8, 8, 2}};
    for (const int quarterTurns : {0, 1}) {
        // At each prescribed orientation only momentum changes between the two snapshots.
        auto points = rotationBox(quarterTurns);
        const auto stationary = readMaterial(control::commit(points));
        prescribeRotation(points);
        const auto rotating = readMaterial(control::commit(points));
        checkPrescribedRotation(rotating.matter, quarterTurns);
        require(std::ranges::equal(*stationary.column, *rotating.column, engine::test::seededReplay::sameMaterial),
                "rotation changed the recovered S04 states");
        const std::array reference{checked(grid::buildGeometry(stationary.matter, box))};
        const std::array regions{checked(grid::buildGeometry(rotating.matter, box))};
        require(regions.front()->voxels.size() == 16 * 8 * 4 &&
                    regions.front()->voxelIndices == reference.front()->voxelIndices,
                "rotation changed native voxel occupancy at fixed geometry");
        const auto shapes = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, {}));
        const auto terrain = checked(render::prepareVoxelTerrain(regions, *rotating.column));
        const auto baseline = checked(render::prepareVoxelTerrain(reference, *stationary.column));
        const auto reading = checked(thermal::readThermodynamics(laws, rotating.matter->fields));
        require(!render::prepareVoxelTerrain(regions, *stationary.column), "rotation accepted another S04 column");
        const auto& geometry = *regions.front();
        const auto projected = checked(render::projectVoxelMaterial(geometry, geometry.voxels.front(), reading));
        const auto published =
            checked(render::projectVoxelMaterial(geometry, geometry.voxels.front(), *rotating.column));
        require(projected && published && projected->texture == published->texture,
                "rotation corner texture differs between S04 reading and published column");
        requireSameTerrain(terrain, baseline);
        requireSameTerrain(terrain, checked(render::prepareVoxelTerrain(regions, reading)));
        const auto image = draw(graphics, terrain, projection, light);
        requireSameImage(image, draw(graphics, baseline, projection, light));
        checkRotatedView(rotating.matter, *shapes, image, projection, quarterTurns);
        saveImage(image, quarterTurns == 0 ? "rotation-front" : "rotation-quarter-turn", graphics);
        if (quarterTurns == 0) {
            checkReadingValidation(points, reading, laws);
        }
    }
}

} // namespace derivean::application::test::voxelTerrain
