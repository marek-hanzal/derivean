#pragma once
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include <algorithm>
#include <limits>

namespace derivean::engine::test::planetChecks {
// Trace +X from the fixed S09c site to its first face. Only the fixture location is selected here.
// Point ownership, contact area, volume and sphere queries are checked independently at this location.
inline world::SpaceBox interfaceVoxel(const planetRun::Snapshot& snapshot, world::Vector3Double site) {
    const auto& matter = snapshot.sample->matter;
    const auto point = checked(world::readPosition(matter, site));
    require(point.material && point.fields == matter->fields, "interface search requires an occupied starting site");
    double exitMeters = std::numeric_limits<double>::infinity();
    for (const auto& plane : world::volumePlanes(matter->fields->extents.at(point.material->point))) {
        if (plane.inward.coordinateX < 0) {
            exitMeters = std::min(exitMeters, -world::planeEvaluation(plane, site) / plane.inward.coordinateX);
        }
    }
    require(exitMeters > 0 && std::isfinite(exitMeters), "the owner has no forward exit along +X");
    site.coordinateX += exitMeters;
    const auto index = voxelGrid::voxelIndexAt(site);
    require(index.has_value(), "the interface probe has no native voxel address");
    return voxelGrid::singleVoxelSpaceBox(*index);
}
} // namespace derivean::engine::test::planetChecks
