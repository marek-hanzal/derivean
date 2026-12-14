#include "mcp/fn/DescribeVoxel.hpp"
#include "mcp/fn/DescribeLocalTerrain.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <algorithm>

namespace derivean::application {
namespace {
using nlohmann::json;
namespace voxelGrid = engine::voxelGrid;

json describeTexture(const render::VoxelMaterial& material) {
    return {{"identifier", std::to_string(material.textureIdentifier)},
            {"component", material.component},
            {"sourcePoint", material.sourcePoint},
            {"temperatureKelvin", material.temperatureKelvin},
            {"liquidVolumeFraction", material.liquidVolumeFraction},
            {"reflectanceAndRoughness", material.texture.reflectanceAndRoughness},
            {"emissionAndGloss", material.texture.emissionAndGloss}};
}

json describeOccupiedVoxel(const voxelGrid::Geometry& geometry, const voxelGrid::Voxel& voxel,
                           const engine::planetRun::MaterialColumn& material) {
    using voxelGrid::VoxelFace;
    json faces = json::array();
    for (const auto face : {VoxelFace::negativeX, VoxelFace::positiveX, VoxelFace::negativeY, VoxelFace::positiveY,
                            VoxelFace::negativeZ, VoxelFace::positiveZ}) {
        if (voxelGrid::hasFace(voxel, face)) {
            faces.push_back(voxelFaceName(face));
        }
    }
    json volumes = json::array();
    for (const auto& contribution : voxelGrid::volumeContributions(geometry, voxel)) {
        volumes.push_back({{"point", contribution.point}, {"occupiedCubicMeters", contribution.occupiedCubicMeters}});
    }
    json exposure = json::array();
    for (const auto& contribution : voxelGrid::exposedContributions(geometry, voxel)) {
        exposure.push_back({{"point", contribution.point}, {"areaSquareMeters", contribution.areaSquareMeters}});
    }
    json data{{"status", "occupied"},
              {"coordinates", describeVoxelIndex(voxel.index)},
              {"exposedFaces", std::move(faces)},
              {"volumeContributions", std::move(volumes)},
              {"exposedContributions", std::move(exposure)}};
    const auto appearance = render::projectVoxelMaterial(geometry, voxel, material);
    if (!appearance) {
        data["textureError"] = appearance.error();
    } else if (*appearance) {
        data["texture"] = describeTexture(**appearance);
    }
    return data;
}
} // namespace

nlohmann::json describeVoxel(const LocalTerrainFrame* local, voxelGrid::VoxelIndex index) {
    json data{{"coordinates", describeVoxelIndex(index)}, {"status", "unavailable"}};
    if (!local || !local->terrain || !local->snapshot) {
        return data;
    }
    const auto& terrain = *local->terrain;
    const auto found = std::ranges::find_if(terrain.regions, [&](const auto& entry) {
        return entry.product && entry.product->geometry &&
               voxelGrid::containsVoxel(entry.product->geometry->box, index);
    });
    if (found != terrain.regions.end()) {
        const auto& geometry = *found->product->geometry;
        if (const auto* voxel = voxelGrid::findVoxel(geometry, index)) {
            data = describeOccupiedVoxel(geometry, *voxel, local->snapshot->material);
        } else {
            data["status"] = "empty";
        }
        const auto region = found->coordinate;
        data["regionCoordinates"] = {std::to_string(region.coordinateX), std::to_string(region.coordinateY),
                                     std::to_string(region.coordinateZ)};
    }
    return data;
}
} // namespace derivean::application
