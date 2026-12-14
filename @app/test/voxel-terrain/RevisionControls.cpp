#include "voxel-terrain/Contracts.hpp"
#include "voxel-terrain/ControlMaterial.hpp"
#include "voxel-terrain/TerrainImage.hpp"

#include "voxel-collision/service/AcquireJoltLibrary.hpp"
#include "voxel-collision/service/CollisionSnapshot.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-stream/service/RegionStream.hpp"

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <map>
#include <semaphore>
#include <thread>

namespace derivean::application::test::voxelTerrain {
namespace {
namespace control = engine::test::voxelControl;
namespace collision = engine::voxelCollision;
namespace grid = engine::voxelGrid;
namespace stream = engine::voxelStream;
using namespace std::chrono_literals;

constexpr std::array area{stream::RegionCoordinate{-1, 0, 0}, stream::RegionCoordinate{0, 0, 0}};
constexpr std::array extendedArea{area[0], area[1], stream::RegionCoordinate{0, 1, 0}};
constexpr std::array reversedArea{area[1], area[0]};
constexpr world::Vector3Double shift{-0.5, 0, 0};

ControlMaterial exposeGap(world::MatterView current) {
    auto points = assignMaterial(control::separatedLayers());
    for (auto& point : points) {
        for (auto& corner : point.extent.cornersMeters) {
            corner = world::addVectors(corner, shift);
        }
    }
    const auto layout = current->layout;
    const auto result = simulation::commitMatter(current, points, layout);
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return readMaterial(std::move(current));
}

stream::Source sourceOf(const ControlMaterial& material) {
    return {{1, material.matter->fields->revision, {}}, material.matter, material.column};
}

stream::RegionStream::FrameHandle waitForFrame(const stream::RegionStream& regions, const stream::Source& source) {
    const auto deadline = std::chrono::steady_clock::now() + 15s;
    do {
        const auto frame = regions.read();
        if (frame) {
            require(frame->source == source, "a late old revision became current");
            require(frame->error.empty(), frame->error);
            for (const auto& region : frame->regions) {
                require(region.status != stream::RegionStatus::failed, region.error);
                if (region.product) {
                    require(region.product->geometry->matter == source.matter,
                            "frame contains geometry from a different revision");
                }
            }
            if (frame->collision && frame->metrics.readyRegionCount == frame->regions.size()) {
                return frame;
            }
        }
        std::this_thread::sleep_for(2ms);
    } while (std::chrono::steady_clock::now() < deadline);
    throw std::runtime_error("timed out waiting for the committed region frame");
}

std::vector<grid::GeometryView> geometryOf(const stream::Frame& frame) {
    std::vector<grid::GeometryView> geometries;
    for (const auto& region : frame.regions) {
        require(region.product && region.product->geometry, "complete region frame has missing geometry");
        geometries.push_back(region.product->geometry);
    }
    return geometries;
}

std::map<grid::VoxelIndex, std::uint64_t> textureTable(const stream::Frame& frame) {
    std::map<grid::VoxelIndex, std::uint64_t> textures;
    for (const auto& geometry : geometryOf(frame)) {
        for (const auto& voxel : geometry->voxels) {
            if (voxel.exposedFaces) {
                const auto appearance = checked(render::projectVoxelMaterial(*geometry, voxel, *frame.source.material));
                require(appearance && textures.emplace(voxel.index, appearance->textureIdentifier).second,
                        "exposed native voxel does not have one unique texture assignment");
            }
        }
    }
    return textures;
}

Image measureFrame(render::device::GraphicsDevice& graphics, const stream::Frame& frame, bool hasGap) {
    const auto projection = controlProjection({0, 0.5, 0.5}, 1.5);
    const auto terrain = checked(render::prepareVoxelTerrain(geometryOf(frame), *frame.source.material));
    auto image = draw(graphics, terrain, projection, {600000, {0, -1, 0}});
    const auto background = pixel(image, 0, 0);
    for (const double horizontalMeters : {-0.25, 0.25}) {
        for (const double heightMeters : {0.125, 0.5, 0.875}) {
            const bool occupied = !hasGap || heightMeters != 0.5;
            const auto contact =
                frame.collision->castRay({horizontalMeters, 1.5, heightMeters}, {horizontalMeters, 0.5, heightMeters});
            require(contact.status == (occupied ? collision::CollisionStatus::hit : collision::CollisionStatus::clear),
                    "Jolt did not report current occupancy on both sides of the region edge");
            require((pixelAt(image, projection, {horizontalMeters, 0, heightMeters}) != background) == occupied,
                    "the GPU image did not show current occupancy on both sides of the region edge");
        }
    }
    auto plane = simulation::test::frontSection(1, 0.5);
    plane.originMeters.coordinateX = -0.5;
    const auto section = checked(world::readSection(frame.source.matter, plane));
    double areaSquareMeters = 0;
    for (const auto& patch : section.patches) {
        areaSquareMeters += patch.areaSquareMeters;
    }
    requireNear(areaSquareMeters, hasGap ? 0.5 : 1, 1e-13, "confirmed S01 section area (m²)");
    std::printf("[voxel-terrain] revision %llu | %zu regions, %zu faces | geometry %.3f ms | Jolt %.3f ms\n",
                static_cast<unsigned long long>(frame.source.revision.revision), frame.metrics.readyRegionCount,
                frame.metrics.surfaceFaceCount, frame.metrics.geometryMilliseconds,
                frame.metrics.collisionMilliseconds);
    return image;
}
} // namespace

void checkPublishedRevision(render::device::GraphicsDevice& graphics) {
    const auto covered = readMaterial(control::commit(assignMaterial(control::separatedLayers(true)), shift));
    const auto exposed = exposeGap(covered.matter);
    const auto oldSource = sourceOf(covered);
    const auto newSource = sourceOf(exposed);
    require(newSource.revision.revision == oldSource.revision.revision + 1,
            "changed occupancy must come from the next committed revision");

    std::binary_semaphore enteredOldWork{0};
    std::binary_semaphore releaseOldWork{0};
    const auto library = collision::acquireJoltLibrary();
    stream::RegionStream regions(
        [&](const stream::Source& source, grid::VoxelBox box,
            std::stop_token) -> std::expected<grid::GeometryView, std::string> {
            // Complete one old region after cancellation using the production geometry builder.
            if (source == oldSource && box.lower.coordinateY > 0) {
                enteredOldWork.release();
                if (!releaseOldWork.try_acquire_for(10s)) {
                    return std::unexpected("timed out releasing the late old region");
                }
            }
            return grid::buildGeometry(source.matter, box);
        },
        [&](const stream::Source&, std::span<const grid::GeometryView> geometry, grid::VoxelIndex origin,
            std::stop_token) {
            return collision::CollisionSnapshot::build(library, geometry, origin);
        });
    const auto request = [&](const stream::Source& source, std::span<const stream::RegionCoordinate> requested) {
        const auto accepted = regions.request(source, 1, requested);
        if (!accepted) {
            throw std::runtime_error(accepted.error());
        }
    };

    request(oldSource, area);
    const auto oldFrame = waitForFrame(regions, oldSource);
    const auto oldImage = measureFrame(graphics, *oldFrame, false);
    request(oldSource, extendedArea);
    require(enteredOldWork.try_acquire_for(10s), "the old region did not reach the blocked build");
    const auto accepted = regions.request(newSource, 1, area);
    const auto pending = regions.read();
    releaseOldWork.release();
    if (!accepted) {
        throw std::runtime_error(accepted.error());
    }
    require(pending && pending->source == newSource && !pending->collision &&
                std::ranges::none_of(pending->regions,
                                     [](const auto& entry) {
                                         return bool(entry.product);
                                     }),
            "the new revision contained stale regions or collision before completion");

    const auto newFrame = waitForFrame(regions, newSource);
    const auto newImage = measureFrame(graphics, *newFrame, true);
    saveImage(oldImage, "revision-covered", graphics);
    saveImage(newImage, "revision-exposed", graphics);
    requireSameImage(oldImage, measureFrame(graphics, *oldFrame, false));

    regions.deactivate();
    request(newSource, reversedArea);
    const auto returned = waitForFrame(regions, newSource);
    require(textureTable(*newFrame) == textureTable(*returned), "returning changed the region texture table");
    requireSameImage(newImage, measureFrame(graphics, *returned, true));
}

} // namespace derivean::application::test::voxelTerrain
