#include "GpuContractTests.hpp"

#include "planet-surface-bond/constant/SurfaceLidBondGeometry.hpp"
#include "planet-surface-clock/fn/EvaluateSurfaceCooling.hpp"
#include "planet-surface-heating/fn/BuildSurfaceHeatingPatch.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-voxel-mesh/fn/BuildSurfaceVoxelFaces.hpp"

#include <algorithm>
#include <array>
#include <cstdio>

namespace derivean::application::test {

namespace {

[[nodiscard]] bool verifiesSubvoxelOpening() {
    using namespace engine::surfaceExplorer;
    using namespace simulation::postImpact;
    const auto cooling = evaluateSurfaceCooling({10.0 * 86400.0, MantleConvection::Disabled});
    if (!cooling) return false;
    const auto& bond = cooling->patch.centerLidBond;
    if (!bond.fractureAgeSeconds || !bond.openingMeters || *bond.openingMeters <= 0.0 ||
        *bond.openingMeters >= surfaceLidBondGeometry.centerSpacingMeters) return false;
    constexpr SurfaceExplorer site{};
    const auto patch = buildSurfaceHeatingPatch(site, *cooling);
    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceVoxelFaces> storage{};
    const auto faces = render::world::buildSurfaceVoxelFaces(patch.relief, storage);
    return faces.empty() && readSurfaceExplorerGroundElevationMeters(site, surfaceRadiusMeters, &patch.relief) == 0.0;
}

} // namespace

bool verifySurfaceContraction() {
    using namespace engine::surfaceExplorer;
    using namespace simulation::postImpact;
    constexpr double hundredDays = 100.0 * 86400.0;
    const auto warm = evaluateSurfaceCooling({hundredDays, MantleConvection::Enabled});
    const auto cold = evaluateSurfaceCooling({hundredDays, MantleConvection::Disabled});
    const auto older = evaluateSurfaceCooling({10.0 * 365.25 * 86400.0, MantleConvection::Disabled});
    if (!warm || !cold || !older) return false;
    constexpr SurfaceExplorer site{};
    const auto uniform = buildSurfaceHeatingPatch(site, *warm);
    const auto depression = buildSurfaceHeatingPatch(site, *cold);
    const auto deeper = buildSurfaceHeatingPatch(site, *older);
    const auto& relief = depression.relief;
    const auto& centralReading = cold->patch.columns[postImpactPatchCenterIndex];
    const double phaseOnly = centralReading.volumeChangeCubicMetersPerSquareMeter -
        centralReading.solidCoolingVolumeChangeCubicMetersPerSquareMeter;
    const auto center = relief.columns[postImpactPatchCenterIndex];
    const auto rim = relief.columns[postImpactPatchSideIndex];
    const bool changesTerrain = uniform.relief.columns[postImpactPatchCenterIndex].topLayer == uniform.relief.reference.topLayer &&
        makeSurfaceVoxelColumn(phaseOnly, surfaceRadiusMeters).topLayer == rim.topLayer &&
        rim.topLayer - center.topLayer == 1 &&
        deeper.relief.columns[postImpactPatchSideIndex].topLayer - deeper.relief.columns[postImpactPatchCenterIndex].topLayer == 5;

    std::array<render::world::SurfaceVoxelFace, render::world::maximumSurfaceVoxelFaces> storage{};
    const auto faces = render::world::buildSurfaceVoxelFaces(relief, storage);
    const double rimElevation = surfaceVoxelColumnElevationMeters(rim);
    const double centerElevation = surfaceVoxelColumnElevationMeters(center);
    const double halfWidth = 0.5 * readSurfaceFootprintWidthMeters(relief);
    const bool exposedRim = std::ranges::any_of(faces, [&](const auto& face) {
        return face.footprintMeters.y == halfWidth && face.footprintMeters.w == halfWidth &&
            face.elevationsAndMaterial.x == centerElevation && face.elevationsAndMaterial.y == rimElevation;
    });

    SurfaceExplorer explorer = site;
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    explorer.chartMeters = {0.0, halfWidth + 0.1};
    explorer.yawRadians = 0.0;
    explorer.pitchRadians = 0.0;
    const auto ground = [&] { return readSurfaceExplorerGroundElevationMeters(explorer, surfaceRadiusMeters, &relief); };
    const bool startsOnRim = ground() == rimElevation;
    advanceSurfaceExplorer(collision, explorer, {.forward = 1.0}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared, 100000.0, 0.12, &relief);
    const bool fallsAtRim = ground() == centerElevation && explorer.altitudeMeters > 0.0 && explorer.radialVelocityMetersPerSecond < 0.0;
    advanceSurfaceExplorer(collision, explorer, {}, surfaceRadiusMeters, surfaceGravityMetersPerSecondSquared, 100000.0, 0.2, &relief);
    const bool landsOnCenter = ground() == centerElevation && explorer.altitudeMeters == 0.0;
    const bool subvoxelOpening = verifiesSubvoxelOpening();
    std::printf("[surface-contraction] extra shrinkage=%d mesh=%d walking=%d subvoxel opening=%d | center %.4f m, rim %.4f m\n",
        changesTerrain, exposedRim, startsOnRim && fallsAtRim && landsOnCenter, subvoxelOpening, centerElevation, rimElevation);
    return changesTerrain && exposedRim && startsOnRim && fallsAtRim && landsOnCenter && subvoxelOpening;
}

} // namespace derivean::application::test
