#include "voxel-material/fn/ProjectVoxelMaterial.hpp"
#include "planet-run/service/MaterialColumn.hpp"
#include "thermodynamic-graph/fn/UniformThermodynamicInput.hpp"
#include "thermodynamic-graph/schema/ThermodynamicReading.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"

namespace derivean::render {
std::expected<std::optional<VoxelMaterial>, std::string> projectVoxelMaterial(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    const simulation::thermal::ThermodynamicView& readings) {
    if (!geometry.matter || !geometry.matter->fields || !readings || readings->fields != geometry.matter->fields ||
        !readings->states.value || readings->states.value->size() != readings->fields->extents.size()) {
        return std::unexpected("voxel material needs S04 readings from its committed S01 fields");
    }
    if (simulation::thermal::hasThermodynamicFieldGradients(readings->fields->fieldGradients)) {
        return std::unexpected("Voxel material needs uniform component and internal energy densities");
    }
    return selectVoxelMaterial(engine::voxelGrid::exposedContributions(geometry, voxel), *readings->states.value);
}

std::expected<std::optional<VoxelMaterial>, std::string> projectVoxelMaterial(
    const engine::voxelGrid::Geometry& geometry, const engine::voxelGrid::Voxel& voxel,
    const engine::planetRun::MaterialColumn& readings) {
    if (!geometry.matter || !readings.belongsTo(geometry.matter->fields)) {
        return std::unexpected("voxel material needs the S04 column from its committed S01 fields");
    }
    return selectVoxelMaterial(engine::voxelGrid::exposedContributions(geometry, voxel), std::span(readings));
}
} // namespace derivean::render
