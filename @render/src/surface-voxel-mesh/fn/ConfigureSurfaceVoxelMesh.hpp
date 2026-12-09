#pragma once

#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-voxel-mesh/fn/BuildSurfaceVoxelFaces.hpp"

namespace derivean::render::world {

[[nodiscard]] inline std::uint32_t configureSurfaceVoxelMesh(PlanetSurfaceUniforms& uniforms,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceHeatingPatch& patch) noexcept {
    using namespace engine::surfaceExplorer;
    const auto& relief = patch.relief;
    uniforms.voxelColumnElevations = {
        static_cast<float>(surfaceVoxelColumnElevationMeters(relief.reference)),
        static_cast<float>(surfaceVoxelColumnElevationMeters(relief.west)),
        static_cast<float>(surfaceVoxelColumnElevationMeters(relief.eastColumn)), 0.0f};
    const auto axisInChart = [&explorer](glm::dvec3 axis) {
        return glm::dvec3{glm::dot(axis, explorer.east), glm::dot(axis, explorer.up), glm::dot(axis, explorer.south)};
    };
    const auto siteUp = axisInChart(relief.up);
    if (siteUp.y <= 0.0) return 0U;
    const auto siteEast = axisInChart(relief.east);
    const auto siteSouth = axisInChart(relief.south);
    uniforms.heatingPatchEast = glm::vec4(glm::dvec4{siteEast, siteEast.y * radiusMeters});
    uniforms.heatingPatchSouth = glm::vec4(glm::dvec4{siteSouth, siteSouth.y * radiusMeters});
    uniforms.heatingPatchUp = glm::vec4(glm::dvec4{siteUp, 0.0});
    // Compute the patch's chart origin in double precision before upload.
    uniforms.heatingPatchOrigin = glm::vec4(glm::dvec4{siteUp.x * radiusMeters,
        (siteUp.y - 1.0) * radiusMeters, siteUp.z * radiusMeters, 0.0});
    uniforms.westEmissionAndColumnWidth = {patch.westEmission, static_cast<float>(readSurfaceFootprintWidthMeters(relief))};
    uniforms.eastEmission = {patch.eastEmission, 0.0f};
    return static_cast<std::uint32_t>(buildSurfaceVoxelFaces(relief, uniforms.voxelFaces).size());
}

} // namespace derivean::render::world
