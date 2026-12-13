#pragma once

#include "planet-probe/fn/DescribeTransfers.hpp"
#include "planet-probe/fn/DescribeVoxel.hpp"

#include "planet-probe/fn/DescribeMaterial.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

// Extra cuts are private to the query and start at the confirmed leaves.
[[nodiscard]] inline nlohmann::json describeVolume(const PlanetMaterials& materials,
                                                   const world::Vector3Double& direction, double depthMeters,
                                                   unsigned horizontalRefinements = 0, unsigned depthRefinements = 0,
                                                   const world::VoxelProbe& probe = {},
                                                   std::optional<std::uint64_t> historyPortionIdentifier = {}) {
    const auto& grid = *materials.inventory->grid;
    if (horizontalRefinements > world::maximumRefinements || depthRefinements > world::maximumRefinements) {
        return nullptr;
    }
    auto partition = materials.inventory->partition;
    auto sample = world::sampleVolume(grid, partition, direction, depthMeters);
    if (!sample) {
        return nullptr;
    }
    for (unsigned level = 0; level < horizontalRefinements + depthRefinements; ++level) {
        const auto division = level < horizontalRefinements ? world::Division::Horizontal : world::Division::Depth;
        if (!world::splitVolume(grid, partition, sample->address, division)) {
            return nullptr;
        }
        sample = world::sampleVolume(grid, partition, direction, depthMeters);
        if (!sample) {
            return nullptr;
        }
    }

    const auto cube = world::probeCube(grid, direction, depthMeters, probe);
    auto voxel = describeVoxel(*materials.inventory, partition, cube);
    if (voxel.is_null()) {
        return nullptr;
    }
    auto faces = nlohmann::json::array();
    for (const auto& part : world::faceParts(grid, partition, sample->address)) {
        const auto& vector = part.outwardAreaVectorSquareMeters;
        nlohmann::json neighbor = nullptr;
        if (part.neighbor) {
            neighbor = {{"address", describeAddress(*part.neighbor)},
                        {"side", part.neighborSide},
                        {"volumeCubicMeters", world::volumeCubicMeters(grid, *part.neighbor)}};
        }
        faces.push_back(
            {{"side", part.side},
             {"areaSquareMeters", part.areaSquareMeters},
             {"outwardAreaVectorSquareMeters", {vector.coordinateX, vector.coordinateY, vector.coordinateZ}},
             {"neighbor", std::move(neighbor)}});
    }
    return {
        {"address", describeAddress(sample->address)},
        {"volumeCubicMeters", sample->volumeCubicMeters},
        {"depthMeters", depthMeters},
        {"surfaceDisplacementMeters",
         materials.inventory->surfaceDisplacementsMeters.empty()
             ? 0.
             : materials.inventory->surfaceDisplacementsMeters.at(world::locateSurfaceCell(grid, direction))},
        {"innerRadiusOnRayMeters", sample->innerRadiusOnRayMeters},
        {"outerRadiusOnRayMeters", sample->outerRadiusOnRayMeters},
        {"planetRadiusMeters", grid.planetRadiusMeters},
        {"outerBoundaryRadiusMeters", grid.outerRadiusMeters},
        {"panelWidth", grid.panelWidth},
        {"voxel", std::move(voxel)},
        {"transferHistory", describeTransferHistory(*materials.inventory, cube.centerMeters, historyPortionIdentifier)},
        {"faceParts", std::move(faces)},
        {"materialProfile", describeMaterial(materials, sample->address, cube.centerMeters)}};
}

} // namespace derivean::simulation::planet
