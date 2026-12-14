#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/GeometryEvidence.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "spatial-accuracy/ShapeDetailSphereBoundary.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <format>
#include <limits>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace collision = engine::voxelCollision;
namespace control = engine::test::voxelControl;
namespace grid = engine::voxelGrid;
namespace spatial = engine::test::spatialAccuracy;
using Clock = std::chrono::steady_clock;
using simulation::hydrostatic::ShellFace;

constexpr double spanMeters = 2.5;
constexpr double pixelSizeMeters = spanMeters / viewport.h;
constexpr double voxelEdgeMeters = 0.125;
constexpr double collisionToleranceMeters = 2e-6;

// Project the S09d exterior triangles along Y. The maximum Z at fixed X occurs on a triangle edge.
double facetSilhouette(const std::vector<ShellFace>& faces, double horizontalMeters) {
    double heightMeters = -std::numeric_limits<double>::infinity();
    for (const auto& face : faces) {
        for (std::size_t edge = 0; edge < face.size(); ++edge) {
            const auto first = face[edge];
            const auto second = face[(edge + 1) % face.size()];
            if (first.coordinateX == horizontalMeters) {
                heightMeters = std::max(heightMeters, first.coordinateZ);
            }
            if ((first.coordinateX < horizontalMeters && horizontalMeters < second.coordinateX) ||
                (second.coordinateX < horizontalMeters && horizontalMeters < first.coordinateX)) {
                const double fraction =
                    (horizontalMeters - first.coordinateX) / (second.coordinateX - first.coordinateX);
                heightMeters = std::max(heightMeters, std::lerp(first.coordinateZ, second.coordinateZ, fraction));
            }
        }
    }
    return heightMeters;
}

double circleHeight(double radiusMeters, double horizontalMeters) {
    return std::sqrt(radiusMeters * radiusMeters - horizontalMeters * horizontalMeters);
}

void checkSphereProfile(const std::vector<ShellFace>& faces, const grid::Geometry& geometry,
                        const collision::CollisionSnapshot& shapes, const Image& image, double witnessMeters) {
    const int column = viewport.x + static_cast<int>((witnessMeters + spanMeters / 2) / pixelSizeMeters);
    const double horizontalMeters = (column - viewport.x + 0.5) * pixelSizeMeters - spanMeters / 2;
    const auto index = *grid::voxelIndexAt({horizontalMeters, 0, 0});
    const grid::Voxel* top = nullptr;
    for (const auto& voxel : geometry.voxels) {
        if (voxel.index.coordinateX == index.coordinateX &&
            (!top || voxel.index.coordinateZ > top->index.coordinateZ)) {
            top = &voxel;
        }
    }
    require(top && grid::hasFace(*top, grid::VoxelFace::positiveZ), "curved silhouette has no projected top face");
    const auto corner = grid::voxelCornerMeters(top->index);
    const double voxelHeightMeters = corner.coordinateZ + voxelEdgeMeters;
    const double depthMeters = corner.coordinateY + voxelEdgeMeters / 2;
    const auto hit = shapes.castRay({horizontalMeters, depthMeters, 1.25}, {horizontalMeters, depthMeters, 0});
    require(hit.status == collision::CollisionStatus::hit && hit.contact && hit.contact->voxel == top->index &&
                hit.contact->face == grid::VoxelFace::positiveZ && !hit.contact->hasVerifiedSupport,
            "Jolt sphere silhouette did not identify the projected top boundary");
    const double collisionHeightMeters = hit.contact->positionMeters.coordinateZ;
    requireNear(collisionHeightMeters, voxelHeightMeters, collisionToleranceMeters, "curved Jolt to voxel error (m)");

    const auto background = pixel(image, 0, 0);
    int row = viewport.y;
    while (row < viewport.y + viewport.h && pixel(image, column, row) == background) {
        ++row;
    }
    require(row < viewport.y + viewport.h, "curved sphere silhouette missing from GPU readback");
    const double imageHeightMeters = spanMeters / 2 - (row - viewport.y) * pixelSizeMeters;
    requireNear(imageHeightMeters, collisionHeightMeters, pixelSizeMeters + collisionToleranceMeters,
                "curved GPU to Jolt error (m)");

    const double analyticHeightMeters = circleHeight(1, horizontalMeters);
    const double facetHeightMeters = facetSilhouette(faces, horizontalMeters);
    const double innerRadius = spatial::shapeDetailInnerRadiusMeters;
    const double outerRadius = spatial::shapeDetailOuterRadiusMeters;
    require(facetHeightMeters >= circleHeight(innerRadius, horizontalMeters) &&
                facetHeightMeters <= circleHeight(outerRadius, horizontalMeters),
            "curved silhouette lies outside the S09d radial certificate");

    // A fully contained voxel in the Y=[0, edge] row must be occupied. Any occupied voxel in this X strip
    // must intersect the outer ball. Use the far and near X edges respectively and allow one voxel in Z.
    const double nearestHorizontalMeters =
        std::min(std::abs(corner.coordinateX), std::abs(corner.coordinateX + voxelEdgeMeters));
    const double farthestHorizontalMeters =
        std::max(std::abs(corner.coordinateX), std::abs(corner.coordinateX + voxelEdgeMeters));
    const double lowerHeightMeters =
        circleHeight(innerRadius, std::hypot(farthestHorizontalMeters, voxelEdgeMeters)) - voxelEdgeMeters;
    const double upperHeightMeters = circleHeight(outerRadius, nearestHorizontalMeters) + voxelEdgeMeters;
    const auto label = std::format("sphere X={:.6f} m", horizontalMeters);
    require(voxelHeightMeters >= lowerHeightMeters && voxelHeightMeters <= upperHeightMeters,
            std::format("{} voxel z={:.9f} m outside [{:.9f}, {:.9f}] m", label, voxelHeightMeters, lowerHeightMeters,
                        upperHeightMeters));
    std::printf("[voxel-terrain] %s | analytic z %.9f m | facet−analytic %+.9f m | voxel−facet %+.9f m | "
                "Jolt−voxel %+.9f m | GPU−Jolt %+.9f m\n",
                label.c_str(), analyticHeightMeters, facetHeightMeters - analyticHeightMeters,
                voxelHeightMeters - facetHeightMeters, collisionHeightMeters - voxelHeightMeters,
                imageHeightMeters - collisionHeightMeters);
}
} // namespace

void checkCurvedSphere(render::device::GraphicsDevice& graphics) {
    const auto start = Clock::now();
    // Same 1 m radius and 1,280 exterior triangles as S09d. Set optical material for rendering this fixture.
    const auto faces = simulation::hydrostatic::unitShellSurface(3);
    control::ControlPoints points;
    points.reserve(faces.size());
    for (const auto& face : faces) {
        points.push_back(control::uniformMatter({{world::Vector3Double{}, face[0], face[1], face[2]}}, 0));
    }
    const auto material = readMaterial(control::commit(assignMaterial(std::move(points))));
    const auto committed = Clock::now();
    const std::array regions{checked(grid::buildGeometry(material.matter, {{-8, -8, -8}, {8, 8, 8}}))};
    const auto built = Clock::now();
    const auto shapes = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, {}));
    const auto terrain = checked(render::prepareVoxelTerrain(regions, *material.column));
    const auto prepared = Clock::now();
    const auto image = draw(graphics, terrain, controlProjection({}, spanMeters), {600000, {0, -1, 0}});
    const auto rendered = Clock::now();
    for (const double horizontalMeters : {-0.8125, -0.5625, -0.3125, 0.0625, 0.3125, 0.5625, 0.8125}) {
        checkSphereProfile(faces, *regions.front(), *shapes, image, horizontalMeters);
    }
    const auto milliseconds = [](auto elapsed) {
        return std::chrono::duration<double, std::milli>(elapsed).count();
    };
    std::printf("[voxel-terrain] sphere | %zu facets | %zu voxels | commit and thermodynamics %.3f ms | voxel geometry "
                "%.3f ms | "
                "Jolt and appearance %.3f ms | GPU readback %.3f ms\n",
                faces.size(), regions.front()->voxels.size(), milliseconds(committed - start),
                milliseconds(built - committed), milliseconds(prepared - built), milliseconds(rendered - prepared));
    saveImage(image, "curved-sphere-side", graphics);
}

} // namespace derivean::application::test::voxelTerrain
