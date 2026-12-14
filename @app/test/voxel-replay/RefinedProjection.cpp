#include "AdaptiveProjection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>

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

render::VoxelMaterialTexture opticalControl(const planetRun::Snapshot& snapshot, std::uint32_t point) {
    // Give each real S04 state the same test patch. Some refined owners are buried in the planet.
    Geometry patch;
    patch.matter = snapshot.sample->matter;
    patch.exposedContributions = {{point, VoxelEdgeMeters * VoxelEdgeMeters}};
    const Voxel voxel{.exposedContributionCount = 1};
    return checked(render::projectVoxelMaterial(patch, voxel, snapshot.material)).value().texture;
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
        require(previous && previous->exposedFaces == 0 && voxel.exposedFaces == 0,
                "the internal interface of two real children created an exposed voxel face");
    }
    for (const auto child : {firstChild, secondChild}) {
        require(std::ranges::contains(after->volumeContributions, child, &world::VolumeContribution::point),
                std::format("seam crop missed refined child {}", child));
    }
}
} // namespace

void checkRefinedMaterial(const planetRun::Snapshot& original, const planetRun::Snapshot& refined) {
    const auto first = original.sample->matter;
    const auto next = refined.sample->matter;
    double maximumTemperatureChangeKelvin = 0;
    double maximumLiquidFractionChange = 0;
    std::size_t childCount = 0;
    std::size_t textureChanges = 0;
    std::map<std::uint32_t, std::uint32_t> firstChildByParent;
    bool sawSiblingSeam = false;
    for (std::uint32_t child = 0; child < next->fields->extents.size(); ++child) {
        const auto& extent = next->fields->extents[child];
        if (std::ranges::contains(first->fields->extents, extent.cornersMeters,
                                  &world::MaterialVolume::cornersMeters)) {
            continue;
        }
        const auto center = world::volumeCentroid(extent);
        const auto before = checked(world::readPosition(first, center));
        require(before.material.has_value(), "new material center entered initial vacuum");
        const auto parent = before.material->point;
        ++childCount;
        const auto [sibling, firstChild] = firstChildByParent.try_emplace(parent, child);
        if (!sawSiblingSeam && !firstChild) {
            if (const auto faceCenter = sharedFaceCenter(next->fields->extents[sibling->second], extent)) {
                checkSiblingSeam(first, next, *faceCenter, sibling->second, child);
                sawSiblingSeam = true;
            }
        }
        textureChanges += opticalControl(original, parent) != opticalControl(refined, child);
        const auto after = checked(world::readPosition(next, center));
        require(after.material && after.material->point == child,
                "refined index did not return its child at its center");
        const auto& earlier = original.material.at(parent);
        const auto& later = refined.material.at(child);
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
    require(sawSiblingSeam,
            "the nonzero-amplitude planet did not exercise a projected interface between real children");
    std::printf("S09f | revision %llu | %zu children | largest S04 temperature change %.17g K | liquid volume fraction "
                "change %.17g | %zu changed binary32 textures for equal exposure\n",
                static_cast<unsigned long long>(next->fields->revision), childCount, maximumTemperatureChangeKelvin,
                maximumLiquidFractionChange, textureChanges);
    require(textureChanges == 0, "S04 roundoff changed the controlled parent-to-child optical projection");
}

} // namespace derivean::engine::test::voxelReplay
