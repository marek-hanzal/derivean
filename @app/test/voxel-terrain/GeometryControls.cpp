#include "voxel-terrain/Contracts.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/GeometryEvidence.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "surface-height/fn/SurfaceHeight.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdio>
#include <format>
#include <numbers>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace control = engine::test::voxelControl;
namespace grid = engine::voxelGrid;
namespace collision = engine::voxelCollision;
namespace view = engine::voxelView;
constexpr double pixelSizeMeters = 2.0 / viewport.h;
constexpr double collisionToleranceMeters = 2e-6;
constexpr render::VoxelLighting testLighting{600000, {0, -std::numbers::sqrt2 / 2, std::numbers::sqrt2 / 2}};

using world::addVectors;
using world::Vector3Double;

struct SideProfile {
    static int column(double horizontalMeters) {
        return viewport.x + static_cast<int>((horizontalMeters + 0.5) / pixelSizeMeters);
    }

    static int row(double heightMeters) {
        return viewport.y + static_cast<int>((1.5 - heightMeters) / pixelSizeMeters);
    }

    static double edgeAtRow(int row) {
        return 1.5 - (row - viewport.y) * pixelSizeMeters;
    }
};

collision::CollisionContact requireHit(const collision::CollisionReading& reading, std::string_view label) {
    require(reading.status == collision::CollisionStatus::hit && reading.contact.has_value(), label);
    return *reading.contact;
}

Image measureSlope(render::device::GraphicsDevice& graphics, const ControlMaterial& material,
                   std::span<const grid::GeometryView> regions, Vector3Double translation, Vector3Double cameraOrigin,
                   std::string_view label) {
    const auto projection = controlProjection(addVectors(translation, {0.5, 0.5, 0.5}), 2, 0, cameraOrigin);
    const auto terrain = checked(render::prepareVoxelTerrain(regions, *material.column));
    auto image = draw(graphics, terrain, projection, testLighting);
    const auto origin = *grid::voxelIndexAt(translation);
    const auto contact = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, origin));
    const auto background = pixel(image, 0, 0);

    for (int slab = 0; slab < 8; ++slab) {
        const double horizontalMeters = (2 * slab + 1) / 16.0;
        const double expectedVoxelTopMeters = (slab + 1) / 8.0;
        const auto start = addVectors(translation, {horizontalMeters, 0.5, 1.25});
        const auto end = addVectors(translation, {horizontalMeters, 0.5, -0.25});
        const auto surface = checked(world::readSurfaceRay(material.matter, start, {0, 0, -1}));
        require(!surface.crossings.empty() && surface.crossings.front().entering, "S01 slope top is missing");
        const auto hit = requireHit(contact->castRay(start, end), "Jolt slope top is missing");
        require(hit.face == grid::VoxelFace::positiveZ, "slope ray hit a non-horizontal wall");
        const double matterHeightMeters =
            surface.crossings.front().positionMeters.coordinateZ - translation.coordinateZ;
        const double collisionHeightMeters = hit.positionMeters.coordinateZ - translation.coordinateZ;
        const int column = SideProfile::column(horizontalMeters);
        int row = viewport.y;
        while (row < viewport.y + viewport.h && pixel(image, column, row) == background) {
            ++row;
        }
        require(row < viewport.y + viewport.h, std::format("GPU slope column {} contains only background", column));
        const double imageHeightMeters = SideProfile::edgeAtRow(row);
        const auto sample = std::format("{} | slope x = {:.4f} m", label, horizontalMeters);
        requireNear(matterHeightMeters, horizontalMeters, 1e-8, sample + " S01 height (m)");
        requireNear(imageHeightMeters, matterHeightMeters, 0.125, sample + " projection error (m)");
        requireNear(collisionHeightMeters, expectedVoxelTopMeters, collisionToleranceMeters,
                    sample + " Jolt height (m)");
        // The first colored pixel brackets the visible edge to one pixel in the unscaled readback.
        requireNear(imageHeightMeters, collisionHeightMeters, pixelSizeMeters + collisionToleranceMeters,
                    sample + " GPU to Jolt error (m)");
        std::printf("[voxel-terrain] %s | S01 z %.6f m | GPU z %.6f m | Jolt z %.6f m | GPU−Jolt %+.9f m\n",
                    sample.c_str(), matterHeightMeters, imageHeightMeters, collisionHeightMeters,
                    imageHeightMeters - collisionHeightMeters);
    }
    return image;
}

void saveLayeredOverhang(render::device::GraphicsDevice& graphics, const Terrain& terrain) {
    const auto initial = checked(view::makeView({0.5, 0.5, 0.5}, {0, 0, 1}));
    const auto turned =
        checked(view::orbit(initial, std::numbers::pi / 6, std::numbers::pi / 14 - initial.elevationRadians));
    const auto framing = checked(view::zoom(turned, initial.spanMeters / 1.8));
    const auto camera = checked(view::project(framing, viewport.w, viewport.h));
    const render::VoxelLighting light{250000, {3.0 / 7, -6.0 / 7, 2.0 / 7}};
    const auto image = draw(graphics, terrain, camera, light);
    const auto ironFront = pixelAt(image, camera, {0.5, 0, 0.125});
    const auto ironSide = pixelAt(image, camera, {1, 0.5, 0.125});
    const auto forsteriteFront = pixelAt(image, camera, {0.5, 0, 0.875});
    const auto forsteriteSide = pixelAt(image, camera, {1, 0.5, 0.875});
    const auto forsteriteTop = pixelAt(image, camera, {0.5, 0.5, 1});
    for (const auto& color : {ironFront, ironSide}) {
        require(color[2] >= color[0] + 4,
                std::format("iron wall RGB ({}, {}, {}) lost its cool tone", color[0], color[1], color[2]));
    }
    for (const auto& color : {forsteriteFront, forsteriteSide, forsteriteTop}) {
        require(color[1] >= color[2] + 12, std::format("forsterite wall or top RGB ({}, {}, {}) lost its olive tone",
                                                       color[0], color[1], color[2]));
    }
    requireSameColor(pixelAt(image, camera, {0.5, 0.5, 0.5}), pixel(image, 0, 0), 0, "layered overhang gap");
    std::printf("[voxel-terrain] layered overhang | iron front RGB (%d, %d, %d) | forsterite front RGB (%d, %d, %d) | "
                "forsterite top RGB (%d, %d, %d)\n",
                ironFront[0], ironFront[1], ironFront[2], forsteriteFront[0], forsteriteFront[1], forsteriteFront[2],
                forsteriteTop[0], forsteriteTop[1], forsteriteTop[2]);
    saveImage(image, "overhang-layered-oblique", graphics);
}
} // namespace

void checkSlope(render::device::GraphicsDevice& graphics) {
    const auto points = assignMaterial(control::slope());
    const auto local = readMaterial(control::commit(points));
    const std::array localRegions{checked(grid::buildGeometry(local.matter, {{0, 0, 0}, {8, 8, 8}}))};
    const auto side = measureSlope(graphics, local, localRegions, {}, {}, "slope-side");
    saveImage(side, "slope-side", graphics);

    constexpr Vector3Double translation{6'370'999.5, 0, -4};
    const auto shifted = readMaterial(control::commit(points, translation));
    const auto base = *grid::voxelIndexAt(translation);
    const auto corner = [&](int horizontal, int depth, int height) {
        return grid::VoxelIndex{base.coordinateX + horizontal, base.coordinateY + depth, base.coordinateZ + height};
    };
    // Two independently prepared regions meet on the real 2 m region boundary at X = 6,371,000 m.
    const std::array shiftedRegions{checked(grid::buildGeometry(shifted.matter, {corner(0, 0, 0), corner(4, 8, 8)})),
                                    checked(grid::buildGeometry(shifted.matter, {corner(4, 0, 0), corner(8, 8, 8)}))};
    const auto rebased = measureSlope(graphics, shifted, shiftedRegions, translation,
                                      addVectors(translation, {1, -2, 3}), "slope-across-region");
    requireSameImage(side, rebased);
    saveImage(rebased, "slope-across-region", graphics);
    checkRotation(graphics);
    checkCurvedSphere(graphics);
}

void checkOverhang(render::device::GraphicsDevice& graphics) {
    auto layers = control::separatedLayers();
    for (auto& point : layers) {
        const bool upper = world::volumeCentroid(point.extent).coordinateZ > 0.5;
        point = control::uniformMatter(point.extent, upper ? 1 : 0);
    }
    const auto physicalLayers = assignMaterial(std::move(layers));
    for (const int vertical : {0, -1}) {
        const Vector3Double shift{0, 0, double(vertical)};
        const auto material = readMaterial(control::commit(physicalLayers, shift));
        const auto base = *grid::voxelIndexAt(shift);
        const std::array regions{checked(
            grid::buildGeometry(material.matter, {{-8, -4, base.coordinateZ - 6}, {16, 12, base.coordinateZ + 14}}))};
        const auto terrain = checked(render::prepareVoxelTerrain(regions, *material.column));
        // S09b supplies verified support only for this prescribed passage control.
        std::vector<grid::VoxelIndex> verifiedSupport;
        for (const auto& voxel : regions.front()->voxels) {
            verifiedSupport.push_back(voxel.index);
        }
        const auto shapes = checked(
            collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, base, verifiedSupport));
        const auto side =
            draw(graphics, terrain, controlProjection(addVectors(shift, {0.5, 0.5, 0.5}), 2), testLighting);
        const auto background = pixel(side, 0, 0);
        const auto column = SideProfile::column(0.5);
        int gapRows = 0;
        for (int row = SideProfile::row(1); row < SideProfile::row(0); ++row) {
            const bool insideGap = row >= SideProfile::row(0.75) && row < SideProfile::row(0.25);
            const bool backgroundRow = pixel(side, column, row) == background;
            require(backgroundRow == insideGap,
                    std::format("overhang side row {} | expected {}", row, insideGap ? "gap" : "matter"));
            gapRows += backgroundRow;
        }
        checkOverhangPassage(material.matter, *shapes, shift.coordinateZ, gapRows * pixelSizeMeters);
        for (const int direction : {1, -1}) {
            // Keep the witness clear of shared voxel edges and the face's triangle diagonal.
            const auto eye = addVectors(shift, {0.53125, 0.578125, 0.5});
            // Place the orthographic near plane at the same point as the Jolt ray origin.
            const auto camera = controlProjection(addVectors(eye, {0, 0, view::depthMeters * direction / 2}), 1.5,
                                                  -direction * std::numbers::pi / 2);
            const auto ray = checked(view::cameraRay(camera, 0.5, 0.5));
            // The orbit uses binary64 trigonometry. Allow its rounding at the 4 m working scale.
            constexpr double cameraTolerance = 1e-14;
            requireNear(world::computeVectorLength(world::subtractVectors(ray.originMeters, eye)), 0, cameraTolerance,
                        "interior camera near-plane position error (m)");
            requireNear(world::computeVectorLength(world::subtractVectors(ray.direction, {0, 0, double(direction)})), 0,
                        cameraTolerance, "interior camera direction error");
            const auto far = addVectors(ray.originMeters, world::scaleVector(ray.direction, ray.maximumDistanceMeters));
            const auto hit =
                requireHit(shapes->castRay(ray.originMeters, far), "overhang interior ray missed the layer");
            requireNear(hit.distanceMeters, 0.25, collisionToleranceMeters, "overhang interior Jolt distance (m)");
            require(hit.face == (direction == 1 ? grid::VoxelFace::negativeZ : grid::VoxelFace::positiveZ),
                    "overhang interior ray hit the wrong face");

            // Rotate the front-view light with the viewing axis so incidence and highlight angles match.
            auto light = testLighting;
            light.towardLight = {testLighting.towardLight.coordinateZ, 0,
                                 direction * testLighting.towardLight.coordinateY};
            const auto image = draw(graphics, terrain, camera, light);
            const auto expected = pixel(side, column, SideProfile::row(direction == 1 ? 0.875 : 0.125));
            const auto actual = pixelAt(image, camera, hit.positionMeters);
            const auto label = direction == 1 ? "forsterite underside" : "iron interior top";
            const bool materialTone = direction == 1 ? expected[1] >= expected[2] + 12 : expected[2] >= expected[0] + 4;
            require(materialTone, std::format("{} lit reference has the wrong material tone, RGB ({}, {}, {})", label,
                                              expected[0], expected[1], expected[2]));
            requireSameColor(actual, expected, 1, label);
            std::printf("[voxel-terrain] %s | base z %d m | lit RGB (%d, %d, %d) | reference RGB (%d, %d, %d)\n", label,
                        vertical, actual[0], actual[1], actual[2], expected[0], expected[1], expected[2]);
            if (vertical == 0) {
                saveImage(image, direction == 1 ? "overhang-inside-up" : "overhang-inside-down", graphics);
            }
        }
        if (vertical == 0) {
            saveImage(side, "overhang-side", graphics);
            saveLayeredOverhang(graphics, terrain);
        } else {
            saveImage(side, "overhang-below-zero", graphics);
        }
    }
}

} // namespace derivean::application::test::voxelTerrain
