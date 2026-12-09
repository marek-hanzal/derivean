#pragma once

#include "phase-change/constant/DryPeridotitePhaseChange.hpp"
#include "planet-surface-heating/fn/ComputeSurfaceEmissionRadiance.hpp"
#include "planet-surface-heating/schema/SurfaceHeatingPatch.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-drop-mesh/fn/BuildSurfaceDropFaces.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-shear-mesh/fn/BuildSurfaceShearFaces.hpp"
#include "surface-strip-mesh/fn/BuildSurfaceStripFaces.hpp"
#include "surface-voxel-box/constant/SurfaceFixtureLayerHeight.hpp"
#include "surface-voxel-mesh/fn/BuildSurfaceVoxelFaces.hpp"

#include <algorithm>

namespace derivean::render::world {

[[nodiscard]] inline std::uint32_t configureSurfaceVoxelMesh(PlanetSurfaceUniforms& uniforms,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const SurfaceHeatingPatch& patch) noexcept {
    using namespace engine::surfaceExplorer;
    const auto& relief = patch.relief;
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
    constexpr auto side = static_cast<float>(::derivean::simulation::postImpact::postImpactPatchColumnsPerSide);
    const auto width = static_cast<float>(readSurfaceFootprintWidthMeters(relief));
    uniforms.patchGeometry.x = width;
    uniforms.patchGeometry.y = 0.5f * side * width;
    uniforms.patchGeometry.w = side;
    for (std::size_t column = 0; column < relief.columns.size(); ++column) {
        uniforms.patchColumns[column] = {patch.emission[column],
            static_cast<float>(surfaceVoxelColumnElevationMeters(relief.columns[column]))};
    }
    const auto faces = std::span{uniforms.voxelFaces};
    uniforms.fixtureLayersPerMeter = static_cast<float>(1.0 / surfaceFixtureLayerHeightMeters);
    if (!patch.fixtureFaces.empty()) {
        uniforms.firstFixtureFaceIndex = 0U;
        std::ranges::copy(patch.fixtureFaces, faces.begin());
        std::ranges::transform(patch.fixtureCellEmissions, uniforms.fixtureCellEmissions.begin(),
            [](glm::vec3 emission) { return glm::vec4(emission, 0.0f); });
        return static_cast<std::uint32_t>(patch.fixtureFaces.size());
    }
    auto faceCount = buildSurfaceVoxelFaces(relief, faces.first<maximumSurfaceVoxelFaces>()).size();
    uniforms.firstFixtureFaceIndex = static_cast<std::uint32_t>(faceCount);
    if (relief.shearPlacement) {
        static const auto carrierEmission = computeSurfaceEmissionRadiance(
            ::derivean::simulation::phaseChange::dryPeridotitePhaseChange.liquidusKelvin);
        uniforms.liquidFixtureEmission = {carrierEmission, 0.0f};
        const auto shearFaces = std::span<SurfaceVoxelFace, maximumSurfaceShearFaces>{faces.data() + faceCount, maximumSurfaceShearFaces};
        faceCount += buildSurfaceShearFaces(relief, shearFaces);
    }
    if (relief.dropPlacement) {
        const auto dropFaces = std::span<SurfaceVoxelFace, maximumSurfaceDropFaces>{faces.data() + faceCount, maximumSurfaceDropFaces};
        faceCount += buildSurfaceDropFaces(relief, dropFaces);
    }
    if (relief.stripPlacement) {
        const auto stripFaces = std::span<SurfaceVoxelFace, maximumSurfaceStripFaces>{faces.data() + faceCount, maximumSurfaceStripFaces};
        faceCount += buildSurfaceStripFaces(relief, stripFaces);
    }
    return static_cast<std::uint32_t>(faceCount);
}

} // namespace derivean::render::world
