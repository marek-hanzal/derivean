#include "AdaptiveProjection.hpp"
#include "hydrostatic-material/fn/Material.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-refinement/fn/RefineMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::engine::test::voxelReplay {
namespace {
using planetChecks::checked;
using namespace voxelGrid;

double liquidVolumeFraction(const simulation::thermodynamics::ComponentPhases& phases) {
    const double fraction =
        phases.liquidVolumeCubicMeters / (phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters);
    require(fraction >= 0 && fraction <= 1, "invalid S04 liquid volume fraction in a refined support");
    return fraction;
}

render::VoxelMaterialTexture opticalControl(const world::MatterView& matter, const planetRun::MaterialColumn& material,
                                            std::uint32_t point) {
    // Give each real S04 state the same test patch. Some refined owners are buried in the planet.
    Geometry patch;
    patch.matter = matter;
    patch.exposedContributions = {{point, VoxelEdgeMeters * VoxelEdgeMeters}};
    const Voxel voxel{.exposedContributionCount = 1};
    return checked(render::projectVoxelMaterial(patch, voxel, material)).value().texture;
}

std::optional<world::Vector3Double> sharedFaceCenter(const world::MaterialVolume& first,
                                                     const world::MaterialVolume& second) {
    world::Vector3Double sum{};
    std::size_t common = 0;
    for (const auto& corner : first.cornersMeters) {
        if (std::ranges::contains(second.cornersMeters, corner)) {
            sum = world::addVectors(sum, corner);
            ++common;
        }
    }
    return common == 3 ? std::optional{world::scaleVector(sum, 1.0 / 3)} : std::nullopt;
}

void checkSiblingSeam(const world::MatterView& original, const world::MatterView& refined,
                      world::Vector3Double faceCenter, std::uint32_t firstChild, std::uint32_t secondChild) {
    const auto index = voxelIndexAt(faceCenter);
    require(index.has_value(), "no voxel coordinate at the real sibling interface");
    const auto [column, row, layer] = *index;
    const VoxelBox crop{{column - 1, row - 1, layer - 1}, {column + 2, row + 2, layer + 2}};
    const auto before = checked(buildGeometry(original, crop));
    const auto after = checked(buildGeometry(refined, crop));
    require(before->voxelIndices == after->voxelIndices && !before->voxels.empty(),
            "partitioning a real support changed occupancy around the child interface");
    for (const auto& voxel : after->voxels) {
        const auto* previous = findVoxel(*before, voxel.index);
        require(previous && previous->exposedFaces == voxel.exposedFaces,
                "the internal interface of two real children changed the exposed voxel faces");
    }
    for (const auto child : {firstChild, secondChild}) {
        require(std::ranges::contains(after->volumeContributions, child, &world::VolumeContribution::point),
                std::format("seam crop missed refined child {}", child));
    }
}

void checkStableSurface(const Geometry& before, const planetRun::MaterialColumn& original, const Geometry& after,
                        const planetRun::MaterialColumn& refined) {
    require(before.voxelIndices == after.voxelIndices && !before.voxels.empty(),
            "partitioning initial matter changed occupancy at the surface control site");
    std::size_t visible = 0;
    for (const auto& voxel : before.voxels) {
        const auto* changed = findVoxel(after, voxel.index);
        require(changed && changed->exposedFaces == voxel.exposedFaces,
                "partitioning initial matter changed exposed voxel faces");
        if (voxel.exposedFaces == 0) {
            continue;
        }
        ++visible;
        const auto originalTexture = checked(render::projectVoxelMaterial(before, voxel, original));
        const auto refinedTexture = checked(render::projectVoxelMaterial(after, *changed, refined));
        require(originalTexture && refinedTexture && originalTexture->component == refinedTexture->component &&
                    originalTexture->texture == refinedTexture->texture,
                "partitioning initial matter changed the control site's rendered texture");
        require(!render::projectVoxelMaterial(after, *changed, original),
                "voxel projection accepted the stale S04 column after repartitioning");
    }
    require(visible > 0, "the control site did not exercise a visible voxel");
}
} // namespace

void checkStationarySubdivision(const planetRun::Snapshot& original, world::Vector3Double surfaceMeters) {
    // Isolate subdivision at a fixed instant. Motion can legitimately change occupancy and temperature.
    const auto first = original.sample->matter;
    const auto index = voxelIndexAt(surfaceMeters);
    require(index.has_value(), "no voxel at the surface check site");
    const auto [column, row, layer] = *index;
    const VoxelBox crop{{column - 1, row - 1, layer - 1}, {column + 2, row + 2, layer + 2}};
    const auto before = checked(buildGeometry(first, crop));
    require(!before->exposedContributions.empty(), "the subdivision control requires a real surface owner");
    const auto parent = before->exposedContributions.front().point;
    const auto split = checked(world::refineMatter(first, std::array{parent}));
    require(split.changes.size() == 1 && split.changes.front().ancestorPoint == parent,
            "the selected surface owner was not split");
    const auto& children = split.changes.front().childPoints;
    const auto& next = split.matter;
    auto recovered = simulation::hydrostatic::recoverMaterialStates(*next->fields);
    require(recovered.has_value(), recovered ? "" : recovered.error().materialError.reason);
    const planetRun::MaterialColumn refined{next->fields, std::move(*recovered)};
    const auto after = checked(buildGeometry(next, crop));
    checkStableSurface(*before, original.material, *after, refined);

    double maximumTemperatureChangeKelvin = 0;
    double maximumLiquidFractionChange = 0;
    std::size_t textureChanges = 0;
    bool sawSiblingSeam = false;
    const auto parentTexture = opticalControl(first, original.material, parent);
    for (const auto child : children) {
        const auto& extent = next->fields->extents.at(child);
        if (!sawSiblingSeam && child != children[0]) {
            if (const auto faceCenter = sharedFaceCenter(next->fields->extents.at(children[0]), extent)) {
                checkSiblingSeam(first, next, *faceCenter, children[0], child);
                sawSiblingSeam = true;
            }
        }
        textureChanges += parentTexture != opticalControl(next, refined, child);
        const auto center = world::volumeCentroid(extent);
        const auto previous = checked(world::readPosition(first, center));
        const auto current = checked(world::readPosition(next, center));
        require(previous.material && previous.material->point == parent && current.material &&
                    current.material->point == child,
                "the child center does not resolve to its parent and then to itself");
        const auto& earlier = original.material.at(parent);
        const auto& later = refined.at(child);
        const double temperatureChangeKelvin = std::abs(later.temperatureKelvin - earlier.temperatureKelvin);
        require(std::isfinite(temperatureChangeKelvin), "nonfinite S04 temperature change at a refined support");
        maximumTemperatureChangeKelvin = std::max(maximumTemperatureChangeKelvin, temperatureChangeKelvin);
        require(earlier.components.size() == later.components.size(), "a child changed its parent's component count");
        for (std::size_t index = 0; index < later.components.size(); ++index) {
            require(earlier.components[index].component == later.components[index].component,
                    "a child changed its parent's component order");
            maximumLiquidFractionChange =
                std::max(maximumLiquidFractionChange, std::abs(liquidVolumeFraction(later.components[index]) -
                                                               liquidVolumeFraction(earlier.components[index])));
        }
    }
    require(sawSiblingSeam, "the stationary partition did not exercise a projected interface between real children");
    std::printf("stationary subdivision | revision %llu | %zu children | largest S04 temperature change %.17g K | "
                "liquid volume fraction change %.17g | %zu changed binary32 textures for equal exposure\n",
                static_cast<unsigned long long>(next->fields->revision), children.size(),
                maximumTemperatureChangeKelvin, maximumLiquidFractionChange, textureChanges);
    require(textureChanges == 0, "S04 roundoff changed the controlled parent-to-child optical projection");
}

} // namespace derivean::engine::test::voxelReplay
