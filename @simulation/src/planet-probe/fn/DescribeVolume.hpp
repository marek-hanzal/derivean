#pragma once

#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <nlohmann/json.hpp>

namespace derivean::simulation::planet {

[[nodiscard]] inline nlohmann::json describeAddress(const world::VolumeAddress& address) {
    return {{"block", address.block},
            {"root", address.root},
            {"offset", address.offset},
            {"horizontalLevel", address.horizontalLevel},
            {"depthLevel", address.depthLevel}};
}

// Refinements are private to the query. Adjacent leaves remain at their original resolution.
[[nodiscard]] inline nlohmann::json describeVolume(const world::WorldGrid& grid, const world::Vector3Double& direction,
                                                   double depthMeters, unsigned horizontalRefinements = 0,
                                                   unsigned depthRefinements = 0) {
    if (horizontalRefinements > world::maximumRefinements || depthRefinements > world::maximumRefinements) {
        return nullptr;
    }
    world::VolumePartition partition;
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
    return {{"address", describeAddress(sample->address)},
            {"volumeCubicMeters", sample->volumeCubicMeters},
            {"depthMeters", depthMeters},
            {"innerRadiusOnRayMeters", sample->innerRadiusOnRayMeters},
            {"outerRadiusOnRayMeters", sample->outerRadiusOnRayMeters},
            {"planetRadiusMeters", grid.planetRadiusMeters},
            {"outerBoundaryRadiusMeters", grid.outerRadiusMeters},
            {"panelWidth", grid.panelWidth},
            {"faceParts", std::move(faces)},
            {"materialProfile", nullptr}};
}

[[nodiscard]] inline nlohmann::json describeVolume(const world::WorldGrid& grid, std::uint32_t surfaceCellIndex,
                                                   double depthMeters, unsigned horizontalRefinements = 0,
                                                   unsigned depthRefinements = 0) {
    if (surfaceCellIndex >= grid.totalCellCount) {
        return nullptr;
    }
    return describeVolume(grid, grid.cellDirections[surfaceCellIndex], depthMeters, horizontalRefinements,
                          depthRefinements);
}

} // namespace derivean::simulation::planet
