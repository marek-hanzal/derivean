#include "voxel-terrain/Contracts.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/SubdivisionAppearance.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "thermodynamics/constant/ComponentKeys.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <numbers>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace control = engine::test::voxelControl;
namespace grid = engine::voxelGrid;
namespace collision = engine::voxelCollision;
namespace material = simulation::thermodynamics;
constexpr grid::VoxelBox controlBox{{-2, -2, -2}, {4, 3, 3}};
constexpr world::Vector3Double firstVoxelCenter{0.0625, 0.0625, 0.0625};
constexpr world::Vector3Double secondVoxelCenter{0.1875, 0.0625, 0.0625};
constexpr world::Vector3Double focus{0.125, 0.0625, 0.0625};

using TextureReading = std::pair<render::VoxelMaterialTexture, std::uint64_t>;

struct MaterialScene {
    ControlMaterial input;
    grid::GeometryView geometry;
    Terrain terrain;
};

MaterialScene prepare(control::ControlPoints points, bool heatComponentB = false) {
    auto input = readMaterial(control::commit(assignMaterial(std::move(points), heatComponentB)));
    auto geometry = checked(grid::buildGeometry(input.matter, controlBox));
    auto terrain = checked(render::prepareVoxelTerrain(std::array{geometry}, *input.column));
    return {std::move(input), std::move(geometry), std::move(terrain)};
}

render::VoxelMaterial appearance(const MaterialScene& scene, const grid::Voxel& voxel) {
    const auto result = checked(render::projectVoxelMaterial(*scene.geometry, voxel, *scene.input.column));
    if (!result) {
        throw std::runtime_error("a visible control voxel has no assigned texture");
    }
    return *result;
}

render::VoxelMaterial appearance(const MaterialScene& scene, grid::VoxelIndex index) {
    const auto* voxel = grid::findVoxel(*scene.geometry, index);
    if (!voxel) {
        throw std::runtime_error("a texture control voxel is missing");
    }
    return appearance(scene, *voxel);
}

std::map<grid::VoxelIndex, TextureReading> allTextures(const MaterialScene& scene) {
    std::map<grid::VoxelIndex, TextureReading> result;
    for (const auto& voxel : scene.geometry->voxels) {
        if (voxel.exposedFaces) {
            const auto chosen = appearance(scene, voxel);
            require(result.emplace(voxel.index, TextureReading{chosen.texture, chosen.textureIdentifier}).second,
                    "more than one assignment for a voxel coordinate");
        }
    }
    return result;
}

void checkTie(const MaterialScene& scene) {
    const auto* voxel = grid::findVoxel(*scene.geometry, {});
    if (!voxel) {
        throw std::runtime_error("the texture tie voxel is missing");
    }
    std::map<std::uint32_t, double> area;
    for (const auto& contribution : grid::exposedContributions(*scene.geometry, *voxel)) {
        const auto components = world::pointComponents(*scene.input.matter->fields, contribution.point);
        require(components.size() == 1, "the geometric texture tie needs pure A and B volumes");
        area[components.front().component] += contribution.areaSquareMeters;
    }
    requireNear(area[material::ironComponent], 5.0 / 128, 1e-14, "tie area A (m²)");
    requireNear(area[material::forsteriteComponent], 5.0 / 128, 1e-14, "tie area B (m²)");
    const auto chosen = appearance(scene, *voxel);
    require(chosen.component == material::ironComponent, "equal exposed shares must select the lower component key");
}

void checkTextureAcrossViews(render::device::GraphicsDevice& graphics) {
    constexpr render::VoxelLighting light{600000, {0, -std::numbers::sqrt2 / 2, std::numbers::sqrt2 / 2}};
    const auto front = controlProjection(focus, 0.375);
    const auto top = controlProjection(focus, 0.375, std::numbers::pi / 2);
    for (const bool tied : {false, true}) {
        auto points = control::textureMixture(tied);
        const auto scene = prepare(points);
        std::ranges::reverse(points);
        const auto reordered = prepare(std::move(points));

        const auto first = appearance(scene, grid::VoxelIndex{});
        const auto second = appearance(scene, grid::VoxelIndex{1, 0, 0});
        require(second.component == material::ironComponent, "the pure A neighbor changed component");
        require(first.component == (tied ? material::ironComponent : material::forsteriteComponent),
                "the first voxel used a face-specific material or resolved the exposed-area tie incorrectly");
        if (tied) {
            checkTie(scene);
            require(first.texture == second.texture && first.textureIdentifier == second.textureIdentifier,
                    "equal physical material must share the same texture and identifier");
        } else {
            require(first.texture != second.texture, "adjacent voxels lost their independent texture assignment");
        }
        const auto frontImage = draw(graphics, scene.terrain, front, light);
        const auto topImage = draw(graphics, scene.terrain, top, light);
        const auto firstFront = pixelAt(frontImage, front, firstVoxelCenter);
        const auto secondFront = pixelAt(frontImage, front, secondVoxelCenter);
        const auto firstTop = pixelAt(topImage, top, firstVoxelCenter);
        const auto secondTop = pixelAt(topImage, top, secondVoxelCenter);
        const auto frontBackground = pixel(frontImage, 0, 0);
        const auto topBackground = pixel(topImage, 0, 0);
        require(firstFront != frontBackground && secondFront != frontBackground && firstTop != topBackground &&
                    secondTop != topBackground,
                "a texture control voxel is missing from the front or top image");
        // The illumination and view angles are mirror-symmetric between the +Z and −Y faces.
        requireSameColor(firstFront, firstTop, 1,
                         "rotating from the B-rich side to the pure A top changed the first voxel appearance");
        requireSameColor(secondFront, secondTop, 1, "rotating changed the pure A neighbor appearance");
        if (tied) {
            requireSameColor(firstFront, secondFront, 1, "the tied voxel differs from its pure A neighbor");
            saveImage(frontImage, "texture-tie", graphics);
        } else {
            require(firstFront != secondFront, "the GPU image lost the adjacent texture transition");
            saveImage(frontImage, "texture-front", graphics);
            saveImage(topImage, "texture-top", graphics);
        }
        require(allTextures(scene) == allTextures(reordered), "the voxel texture table depends on point order");
        requireSameImage(frontImage, draw(graphics, reordered.terrain, front, light));
        requireSameImage(frontImage, draw(graphics, scene.terrain, front, light));
    }
}

Color nightResponse(const render::VoxelMaterialTexture& texture, double halfResponse) {
    // At zero irradiance the S04 emission goes directly through the documented exposure and sRGB transfer.
    const auto& emission = texture.emissionAndGloss;
    const double peak = std::max({0.0, double(emission[0]), double(emission[1]), double(emission[2])});
    Color output{};
    for (std::size_t channel = 0; channel < output.size(); ++channel) {
        const double linear = std::max(0.0, double(emission[channel])) / (halfResponse + peak);
        const double display = linear <= 0.0031308 ? 12.92 * linear : 1.055 * std::pow(linear, 1 / 2.4) - 0.055;
        output[channel] = static_cast<int>(std::lround(255 * display));
    }
    return output;
}

void checkEmission(render::device::GraphicsDevice& graphics) {
    constexpr render::VoxelLighting darkness{0};
    const auto top = controlProjection(focus, 0.375, std::numbers::pi / 2);
    const auto cold = prepare(control::textureMixture());
    const auto hot = prepare(control::textureMixture(), true);
    const auto coldTexture = appearance(cold, grid::VoxelIndex{});
    const auto hotTexture = appearance(hot, grid::VoxelIndex{});
    requireNear(coldTexture.temperatureKelvin, 1200, 0.01, "cold exposed S04 temperature (K)");
    requireNear(hotTexture.temperatureKelvin, 2700, 0.01, "hot exposed S04 temperature (K)");
    require(hotTexture.liquidVolumeFraction > 0.5, "high-temperature S04 forsterite should be predominantly liquid");
    require(hotTexture.texture.emissionAndGloss[0] > coldTexture.texture.emissionAndGloss[0],
            "recovered heat did not increase the S04 emission texture");
    const auto coldImage = draw(graphics, cold.terrain, top, darkness);
    const auto hotImage = draw(graphics, hot.terrain, top, darkness);
    const auto coldColor = pixelAt(coldImage, top, firstVoxelCenter);
    const auto hotColor = pixelAt(hotImage, top, firstVoxelCenter);
    requireSameColor(coldColor, nightResponse(coldTexture.texture, darkness.halfResponseWattsPerSquareMeterSteradian),
                     1, "cold S04 emission after the display response");
    requireSameColor(hotColor, nightResponse(hotTexture.texture, darkness.halfResponseWattsPerSquareMeterSteradian), 1,
                     "hot S04 emission after the display response");
    std::printf("[voxel-terrain] night S04 %.1f K → RGB (%d, %d, %d), %.1f K → RGB (%d, %d, %d)\n",
                coldTexture.temperatureKelvin, coldColor[0], coldColor[1], coldColor[2], hotTexture.temperatureKelvin,
                hotColor[0], hotColor[1], hotColor[2]);
    require(hotColor[0] - coldColor[0] > 4, "the exposed hot voxel does not emit red light without a lamp");
    const auto coldNeighbor = pixelAt(coldImage, top, secondVoxelCenter);
    const auto hotNeighbor = pixelAt(hotImage, top, secondVoxelCenter);
    require(coldNeighbor != pixel(coldImage, 0, 0) && hotNeighbor != pixel(hotImage, 0, 0),
            "the independent cold neighbor disappeared from a night image");
    requireSameColor(coldNeighbor, hotNeighbor, 0, "the hot source changed its independent cold neighbor");
    saveImage(hotImage, "hot-exposure-night", graphics);

    const auto coldCoating = prepare(coatedVoxel());
    const auto hotCoating = prepare(coatedVoxel(), true);
    requireNear(hotCoating.input.column->at(0).temperatureKelvin, 2700, 0.01, "hidden core S04 temperature (K)");
    const auto coating = appearance(hotCoating, grid::VoxelIndex{});
    require(coating.component == material::ironComponent, "the hot core must retain an exposed iron shell");
    require(allTextures(coldCoating) == allTextures(hotCoating), "the covered B core contaminated the voxel texture");
    const auto hidden = draw(graphics, hotCoating.terrain, top, darkness);
    const auto shellColor = pixelAt(hidden, top, firstVoxelCenter);
    require(shellColor != pixel(hidden, 0, 0), "the iron shell disappeared from the night image");
    requireSameColor(shellColor, nightResponse(coating.texture, darkness.halfResponseWattsPerSquareMeterSteradian), 1,
                     "the iron shell's night color disagrees with its own S04 emission");
    requireSameImage(hidden, draw(graphics, coldCoating.terrain, top, darkness));
    saveImage(hidden, "hidden-hot-core-night", graphics);

    const auto shapes =
        checked(collision::CollisionSnapshot::build(collision::acquireJoltLibrary(), std::array{hot.geometry}, {}));
    constexpr world::Vector3Double start{0.0625, -0.0625, 0.0625};
    constexpr world::Vector3Double end{0.0625, 0.1875, 0.0625};
    const auto hit = shapes->castRay(start, end);
    const auto support = shapes->castRay(start, end, collision::CollisionSurface::verifiedSupport);
    require(hit.status == collision::CollisionStatus::hit && hit.contact && !hit.contact->hasVerifiedSupport &&
                support.status == collision::CollisionStatus::clear,
            "the exposed liquid must be selectable and must provide no verified support");
}
} // namespace

void checkMaterialAppearance(render::device::GraphicsDevice& graphics) {
    checkTextureAcrossViews(graphics);
    checkEmission(graphics);
    checkSubdivisionAppearance(graphics);
}

} // namespace derivean::application::test::voxelTerrain
