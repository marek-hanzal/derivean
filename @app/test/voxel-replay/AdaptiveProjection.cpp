#include "AdaptiveProjection.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-run/RunExpectations.hpp"
#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-control/StreamChecks.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <algorithm>
#include <cstdio>
#include <limits>
#include <map>
#include <semaphore>

namespace derivean::engine::test::voxelReplay {
namespace {
using planetChecks::accept;
using planetChecks::checked;
using namespace voxelGrid;

void checkInventory(const Geometry& geometry, VoxelIndex index, const Voxel* voxel) {
    constexpr double relativeRoundoff = 64 * std::numeric_limits<double>::epsilon();
    const auto exact = checked(world::readAnalyticVolume(geometry.matter, singleVoxelSpaceBox(index)));
    const double cutoff = 0.5 * exact.queryCubicMeters;
    const auto where = std::format("voxel ({}, {}, {})", index.coordinateX, index.coordinateY, index.coordinateZ);
    // Ignore only the numerical tie interval; the distinct exact shapes are tested in the engine seam controls.
    if (std::abs(exact.occupiedCubicMeters - cutoff) > relativeRoundoff * exact.queryCubicMeters) {
        require((voxel != nullptr) == (exact.occupiedCubicMeters > cutoff),
                std::format("{} occupancy disagrees with exact {} m³ vs half-filled {} m³", where,
                            exact.occupiedCubicMeters, cutoff));
    }
    if (!voxel) {
        return;
    }
    std::map<std::uint32_t, world::CompensatedSum> projectedMass;
    world::CompensatedSum projectedVolume;
    for (const auto& contribution : volumeContributions(geometry, *voxel)) {
        world::accumulate(projectedVolume, contribution.occupiedCubicMeters);
        for (const auto& [component, kilograms] :
             world::pointComponents(*geometry.matter->fields, contribution.point)) {
            world::accumulate(projectedMass[component], contribution.fractionOfPoint * kilograms);
        }
    }
    // Clipping and scaling each positive contribution, then summing in binary64, accrues no cancellation.
    compare(world::combined(projectedVolume), exact.occupiedCubicMeters, where + " occupied volume [m³]",
            relativeRoundoff * exact.queryCubicMeters);
    require(projectedMass.size() == exact.components.size(), where + " changed occupied component keys");
    for (const auto& [component, kilograms] : exact.components) {
        require(projectedMass.contains(component), std::format("{} missing component {}", where, component));
        compare(world::combined(projectedMass.at(component)), kilograms,
                std::format("{} component {} [kg]", where, component),
                relativeRoundoff * world::totalMassKilograms(exact));
    }
}

double liquidVolumeFraction(const simulation::thermodynamics::ComponentPhases& phases) {
    return phases.liquidVolumeCubicMeters / (phases.solidVolumeCubicMeters + phases.liquidVolumeCubicMeters);
}

render::VoxelMaterialTexture opticalControl(const planetRun::Snapshot& snapshot, std::uint32_t point) {
    // Give each real S04 state the same test patch. Some refined owners are buried in the planet.
    Geometry patch;
    patch.matter = snapshot.sample->matter;
    patch.exposedContributions = {{point, VoxelEdgeMeters * VoxelEdgeMeters}};
    const Voxel voxel{.exposedContributionCount = 1};
    return checked(render::projectVoxelMaterial(patch, voxel, snapshot.material)).value().texture;
}
} // namespace

void checkVoxelSeam(const Geometry& streamed, VoxelIndex picked) {
    const auto [column, row, layer] = picked;
    const VoxelBox left{{column, row - 1, layer}, {column + 1, row, layer + 1}};
    const VoxelBox right{{column, row, layer}, {column + 1, row + 1, layer + 1}};
    const auto combined = checked(buildGeometry(streamed.matter, {left.lower, right.upper}));
    for (const auto box : {left, right}) {
        const auto separate = checked(buildGeometry(streamed.matter, box));
        const auto* single = findVoxel(*separate, box.lower);
        const auto* joined = findVoxel(*combined, box.lower);
        require((single != nullptr) == (joined != nullptr), "cropping a planetary seam changed occupancy");
        checkInventory(*combined, box.lower, joined);
        if (!single) {
            continue;
        }
        require(single->exposedFaces == joined->exposedFaces &&
                    std::ranges::equal(
                        exposedContributions(*separate, *single), exposedContributions(*combined, *joined),
                        [](const auto& first, const auto& second) {
                            return first.point == second.point && first.areaSquareMeters == second.areaSquareMeters;
                        }),
                "cropping a planetary seam changed exposed faces or physical surface contributions");
    }
    const auto* live = findVoxel(streamed, picked);
    const auto* joint = findVoxel(*combined, picked);
    require(live && joint && live->exposedFaces == joint->exposedFaces, "streamed collision differs from joined crop");
}

void checkRefinedMaterial(const planetRun::Snapshot& original, const planetRun::Snapshot& refined) {
    const auto first = original.sample->matter;
    const auto next = refined.sample->matter;
    double maximumTemperatureChangeKelvin = 0;
    double maximumLiquidFractionChange = 0;
    std::size_t childCount = 0;
    std::size_t textureChanges = 0;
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
        textureChanges += opticalControl(original, parent) != opticalControl(refined, child);
        const auto after = checked(world::readPosition(next, center));
        require(after.material && after.material->point == child,
                "refined index did not return its child at its center");
        const auto& earlier = original.material.at(parent);
        const auto& later = refined.material.at(child);
        maximumTemperatureChangeKelvin =
            std::max(maximumTemperatureChangeKelvin, std::abs(later.temperatureKelvin - earlier.temperatureKelvin));
        require(earlier.components.size() == later.components.size(), "a child changed its parent's component count");
        for (std::size_t index = 0; index < later.components.size(); ++index) {
            require(earlier.components[index].component == later.components[index].component,
                    "a child changed its parent's component order");
            maximumLiquidFractionChange =
                std::max(maximumLiquidFractionChange, std::abs(liquidVolumeFraction(later.components[index]) -
                                                               liquidVolumeFraction(earlier.components[index])));
        }
    }
    require(childCount > 0, "the nonzero-amplitude planet did not publish refined S01 owners");
    std::printf("S09f | revision %llu | %zu children | largest S04 temperature change %.17g K | liquid volume fraction "
                "change %.17g | %zu changed binary32 textures for equal exposure\n",
                static_cast<unsigned long long>(next->fields->revision), childCount, maximumTemperatureChangeKelvin,
                maximumLiquidFractionChange, textureChanges);
    require(textureChanges == 0, "S04 roundoff changed the controlled parent-to-child optical projection");
}

void checkStableSurface(const voxelStream::Source& original, const voxelStream::Source& refined,
                        world::Vector3Double surfaceMeters) {
    const auto index = voxelIndexAt(surfaceMeters);
    require(index.has_value(), "no voxel at the surface check site");
    const auto [column, row, layer] = *index;
    const VoxelBox crop{{column - 1, row - 1, layer - 1}, {column + 2, row + 2, layer + 2}};
    const auto before = checked(buildGeometry(original.matter, crop));
    const auto after = checked(buildGeometry(refined.matter, crop));
    require(before->voxelIndices == after->voxelIndices && !before->voxels.empty(),
            "partitioning initial matter changed occupancy at the surface control site");
    std::size_t visible = 0;
    for (const auto& voxel : before->voxels) {
        const auto* changed = findVoxel(*after, voxel.index);
        require(changed && changed->exposedFaces == voxel.exposedFaces,
                "partitioning initial matter changed exposed voxel faces");
        if (voxel.exposedFaces == 0) {
            continue;
        }
        ++visible;
        const auto originalTexture = checked(render::projectVoxelMaterial(*before, voxel, *original.material));
        const auto refinedTexture = checked(render::projectVoxelMaterial(*after, *changed, *refined.material));
        require(originalTexture && refinedTexture && originalTexture->component == refinedTexture->component &&
                    originalTexture->texture == refinedTexture->texture,
                "partitioning initial matter changed the control site's rendered texture");
        require(!render::projectVoxelMaterial(*after, *changed, *original.material),
                "voxel projection accepted the stale S04 column after repartitioning");
    }
    require(visible > 0, "the control site did not exercise a visible voxel");
}

void checkLateCollision(const voxelStream::Source& previous, const voxelStream::Source& next,
                        world::Vector3Double surfaceMeters) {
    using namespace std::chrono_literals;
    using voxelStream::RegionStream;
    const auto region = voxelStream::regionContaining(surfaceMeters);
    require(region.has_value(), "no collision region at the planetary check site");
    const auto library = voxelCollision::acquireJoltLibrary();
    std::binary_semaphore oldBuilt{0};
    std::binary_semaphore releaseOld{0};
    RegionStream::CollisionView superseded;
    bool cancelled = false;
    RegionStream stream(
        [](const voxelStream::Source& source, VoxelBox box, std::stop_token) {
            return buildGeometry(source.matter, box);
        },
        [&](const voxelStream::Source& source, std::span<const RegionStream::GeometryView> regions, VoxelIndex origin,
            std::stop_token stop) {
            auto result = voxelCollision::CollisionSnapshot::build(library, regions, origin);
            if (source == previous) {
                if (result) {
                    superseded = *result;
                }
                oldBuilt.release();
                if (!releaseOld.try_acquire_for(10s)) {
                    return decltype(result)(std::unexpected("timed out waiting to replace the previous collision"));
                }
                cancelled = stop.stop_requested();
            }
            return result;
        });
    const auto regions = std::array{*region};
    constexpr std::uint64_t selection = 1;
    accept(stream.request(previous, selection, regions));
    require(oldBuilt.try_acquire_for(10s), "the previous collision build did not reach the release gate");
    const auto requested = stream.request(next, selection, regions);
    const auto pending = stream.read();
    releaseOld.release();
    accept(requested);
    require(superseded && pending && pending->source == next && pending->metrics.readyRegionCount == 0 &&
                !pending->collision,
            "a replacement source inherited old regions or collision");
    const auto ready = voxelControl::readyFrame(stream, next, selection);
    require(cancelled && ready->collision != superseded &&
                ready->regions.front().product->geometry->matter == next.matter,
            "late geometry or collision reached the replacement source");
}
} // namespace derivean::engine::test::voxelReplay
