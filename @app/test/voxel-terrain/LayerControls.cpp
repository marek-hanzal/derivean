#include "voxel-terrain/Contracts.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "globe/Readback.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"

#include <format>

namespace derivean::application::test::voxelTerrain {
namespace {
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
    const auto surface = checked(render::prepareGlobe(source, section, cutViewport, true, 1, cache));
    const auto image = globe::draw(graphics, surface);
    // Each X sample crosses the analytic B centerline. The 5 cm band is 12.8 pixels thick at this scale.
    for (int slab = 0; slab < 16; ++slab) {
        const double horizontalMeters = (2 * slab + 1) / 16.0;
        const double midBandMeters = 0.125 + 0.25 * horizontalMeters;
        const int column = cutViewport.x + static_cast<int>(horizontalMeters * 256);
        const int row = cutViewport.y + static_cast<int>((1 - midBandMeters) * 256);
        requireSameColor(pixel(image, column, row), {28, 91, 188}, 1, "S01 cut B band");
        requireSameColor(pixel(image, column, row - 10), {202, 47, 27}, 1, "S01 cut above band");
        requireSameColor(pixel(image, column, row + 10), {202, 47, 27}, 1, "S01 cut below band");
    }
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
    const render::VoxelLighting light{600000, {0, -1, 0}};
    const auto image = draw(graphics, first, projection, light);
    requireSameImage(image, draw(graphics, reference, projection, light));
    require(pixelAt(image, projection, {0, 0, 0.5}) != pixel(image, 0, 0), "the region seam left a visible gap");
    saveImage(image, "inclined-layer-local", graphics);
    saveLayerSection(graphics, input);
    checkLayerAreas(input);
}

} // namespace derivean::application::test::voxelTerrain
