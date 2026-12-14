#include "voxel-terrain/Contracts.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "globe/Readback.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <numbers>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace collision = engine::voxelCollision;
namespace control = engine::test::voxelControl;
namespace grid = engine::voxelGrid;
namespace material = simulation::thermodynamics;

void checkLayerAreas(const ControlMaterial& input) {
    for (const int left : {-1, 0}) {
        const double leftMeters = left;
        for (const double depthMeters : {0.0, 0.5}) {
            auto plane = simulation::test::frontSection(1, depthMeters);
            plane.originMeters.coordinateX = leftMeters;
            const auto section = checked(world::readSection(input.matter, plane));
            requireNear(simulation::test::componentArea(section, material::ironComponent), 0.95, 1e-13,
                        "inclined S01 wall A (m²)");
            requireNear(simulation::test::componentArea(section, material::forsteriteComponent), 0.05, 1e-13,
                        "inclined S01 wall B (m²)");
        }
        const world::SectionPlane top{{leftMeters, 0, 1}, {1, 0, 0}, {0, 1, 0}, false};
        const auto section = checked(world::readSection(input.matter, top));
        requireNear(simulation::test::componentArea(section, material::ironComponent), 1.0, 1e-13,
                    "inclined S01 top A (m²)");
        requireNear(simulation::test::componentArea(section, material::forsteriteComponent), 0.0, 0.0,
                    "inclined S01 top B (m²)");
    }
}

void saveLayerSection(render::device::GraphicsDevice& graphics, const ControlMaterial& input) {
    namespace view = engine::planetView;
    auto plane = simulation::test::frontSection(2, 0.5);
    plane.originMeters.coordinateX = -1;
    view::Projection section{};
    section.fields = input.matter->fields;
    section.section = checked(world::readSection(input.matter, plane));
    section.scale = {view::Layer::iron, 0, 100, "%"};
    for (std::size_t point = 0; point < section.fields->extents.size(); ++point) {
        const auto components = world::pointComponents(*section.fields, point);
        require(components.size() == 1, "layer cut must use two pure components");
        section.valuesByPoint.push_back(components.front().component == material::ironComponent ? 100.0 : 0.0);
    }
    const simulation::gravity::GravityMechanics mechanics{};
    const view::Source source{input.matter, *input.column, mechanics, {}};
    render::GlobeCache cache;
    constexpr SDL_Rect cutViewport{17, 11, 512, 256};
    const auto surface = checked(render::prepareGlobe(source, section, cutViewport, nullptr, 1, cache));
    const auto image = globe::draw(graphics, surface);
    int minimumBandRows = cutViewport.h;
    int maximumBandRows = 0;
    constexpr Color bandColor{28, 91, 188};
    constexpr Color ironColor{202, 47, 27};
    // Check both sides of the region seam as well as the interior. Each pixel column cuts the analytic
    // 0.05 m vertical band at its own pixel center, so 12 or 13 blue rows are expected at this scale.
    for (int across = 0; across < cutViewport.w; ++across) {
        const double horizontalMeters = (across + 0.5) / cutViewport.h;
        const double bottomMeters = 0.1 + 0.25 * horizontalMeters;
        const double topMeters = bottomMeters + 0.05;
        const int column = cutViewport.x + across;
        const int middle = cutViewport.y + static_cast<int>((1 - (bottomMeters + topMeters) / 2) * cutViewport.h);
        requireSameColor(pixel(image, column, middle), bandColor, 1, "visible S01 cut B band");
        int first = middle;
        int last = middle;
        while (first > cutViewport.y && pixel(image, column, first - 1) == pixel(image, column, middle)) {
            --first;
        }
        while (last + 1 < cutViewport.y + cutViewport.h &&
               pixel(image, column, last + 1) == pixel(image, column, middle)) {
            ++last;
        }
        const auto label = std::format("S01 cut pixel {} X={:.6f} m", across, horizontalMeters - 1);
        require(first > cutViewport.y && last + 1 < cutViewport.y + cutViewport.h,
                label + " band reaches the cut viewport boundary");
        requireSameColor(pixel(image, column, first - 1), ironColor, 1, "S01 cut above band");
        requireSameColor(pixel(image, column, last + 1), ironColor, 1, "S01 cut below band");
        const double pixelSizeMeters = 1.0 / cutViewport.h;
        requireNear(1 - (first - cutViewport.y) * pixelSizeMeters, topMeters, pixelSizeMeters,
                    label + " upper band edge (m)");
        requireNear(1 - (last + 1 - cutViewport.y) * pixelSizeMeters, bottomMeters, pixelSizeMeters,
                    label + " lower band edge (m)");
        const int bandRows = last - first + 1;
        requireNear(bandRows * pixelSizeMeters, 0.05, pixelSizeMeters, label + " band thickness (m)");
        minimumBandRows = std::min(minimumBandRows, bandRows);
        maximumBandRows = std::max(maximumBandRows, bandRows);
    }
    std::printf("[voxel-terrain] 0.05 m layer | S01 cut %.8f–%.8f m across %d columns\n",
                static_cast<double>(minimumBandRows) / cutViewport.h,
                static_cast<double>(maximumBandRows) / cutViewport.h, cutViewport.w);
    saveImage(image, "inclined-layer-section", graphics);
}

void checkNativeCube(const grid::Geometry& region, const engine::planetRun::MaterialColumn& column) {
    require(region.voxels.size() == 512, "the one-metre cube must contain 8 × 8 × 8 native voxels");
    const auto lower = region.box.lower.coordinateX;
    for (int across = 0; across < 8; ++across) {
        for (int depth = 0; depth < 8; ++depth) {
            for (int height = 0; height < 8; ++height) {
                const auto* voxel = grid::findVoxel(region, {lower + across, depth, height});
                require(voxel != nullptr, "a native voxel is missing from the S01 control cube");
                if (depth == 0) {
                    const auto appearance = checked(render::projectVoxelMaterial(region, *voxel, column));
                    require(appearance && appearance->component == material::ironComponent,
                            std::format("A must dominate the projected front at voxel ({}, 0, {})", lower + across,
                                        height));
                }
            }
        }
    }
}

void checkLocalProjection(const ControlMaterial& input, const collision::CollisionSnapshot& shapes, const Image& image,
                          const engine::voxelView::Projection& projection) {
    const auto background = pixel(image, 0, 0);
    double maximumImageErrorMeters = 0;
    for (int slab = 0; slab < 16; ++slab) {
        const double horizontalMeters = (2 * slab + 1) / 16.0 - 1;
        const double middleBandMeters = 0.125 + 0.25 * (horizontalMeters + 1);
        const auto label = std::format("local layer X={:.4f} m", horizontalMeters);
        const auto iron = pixelAt(image, projection, {horizontalMeters, 0, 0.875});
        require(iron[2] >= iron[0] + 4, label + " reference voxel is missing iron appearance");
        for (const double offsetMeters : {-0.02, 0.0, 0.02}) {
            requireSameColor(pixelAt(image, projection, {horizontalMeters, 0, middleBandMeters + offsetMeters}), iron,
                             1, label + " merged B band color");
        }

        const world::Vector3Double start{horizontalMeters, 0.5625, 1.25};
        const auto physical = checked(world::readSurfaceRay(input.matter, start, {0, 0, -1}));
        const auto hit = shapes.castRay(start, {horizontalMeters, 0.5625, 0.875});
        require(!physical.crossings.empty() && physical.crossings.front().entering, label + " physical top is missing");
        require(hit.status == collision::CollisionStatus::hit && hit.contact &&
                    hit.contact->face == grid::VoxelFace::positiveZ && !hit.contact->hasVerifiedSupport,
                label + " Jolt top is missing");
        requireNear(physical.crossings.front().positionMeters.coordinateZ, 1.0, 1e-12, label + " physical top (m)");
        const double collisionHeightMeters = hit.contact->positionMeters.coordinateZ;
        requireNear(collisionHeightMeters, 1.0, 2e-6, label + " Jolt to voxel error (m)");
        const int column =
            viewport.x + viewport.w / 2 + static_cast<int>(std::floor(horizontalMeters / projection.metersPerPixel));
        int row = viewport.y;
        while (row < viewport.y + viewport.h && pixel(image, column, row) == background) {
            ++row;
        }
        require(row < viewport.y + viewport.h, label + " GPU top is missing");
        const double imageHeightMeters =
            0.5 + projection.heightMeters / 2 - (row - viewport.y) * projection.metersPerPixel;
        const double imageErrorMeters = std::abs(imageHeightMeters - collisionHeightMeters);
        requireNear(imageErrorMeters, 0, projection.metersPerPixel + 2e-6, label + " GPU to Jolt error (m)");
        maximumImageErrorMeters = std::max(maximumImageErrorMeters, imageErrorMeters);
    }
    std::printf("[voxel-terrain] 0.05 m layer | 16 native columns retain iron appearance | exterior z = 1 m | "
                "maximum GPU to Jolt top error %.9f m\n",
                maximumImageErrorMeters);
}
} // namespace

void checkInclinedLayer(render::device::GraphicsDevice& graphics) {
    const auto input = readMaterial(control::commit(assignMaterial(control::inclinedLayer()), {-1, 0, 0}));
    checkLayerAreas(input);
    const std::array regions{checked(grid::buildGeometry(input.matter, {{-8, 0, 0}, {0, 8, 8}})),
                             checked(grid::buildGeometry(input.matter, {{0, 0, 0}, {8, 8, 8}}))};
    const std::array combined{checked(grid::buildGeometry(input.matter, {{-8, 0, 0}, {8, 8, 8}}))};
    for (const auto& region : regions) {
        checkNativeCube(*region, *input.column);
    }
    const auto first = checked(render::prepareVoxelTerrain(regions, *input.column));
    const auto reference = checked(render::prepareVoxelTerrain(combined, *input.column));
    const auto projection = controlProjection({0, 0.5, 0.5}, 2.5);
    const render::VoxelLighting light{600000, {0, -std::numbers::sqrt2 / 2, std::numbers::sqrt2 / 2}};
    const auto image = draw(graphics, first, projection, light);
    requireSameImage(image, draw(graphics, reference, projection, light));
    require(pixelAt(image, projection, {0, 0, 0.5}) != pixel(image, 0, 0), "the region seam left a visible gap");
    const auto shapes = checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), regions, {}));
    checkLocalProjection(input, *shapes, image, projection);
    saveImage(image, "inclined-layer-local", graphics);
    saveLayerSection(graphics, input);
    checkLayerAreas(input);
}

} // namespace derivean::application::test::voxelTerrain
