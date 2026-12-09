#include "planet-surface-drop/fn/AdvanceSurfaceDropTrial.hpp"

#include "elastic-shear/fn/EvaluateSimpleShear.hpp"
#include "planet-surface-drop/constant/SurfaceDropFixture.hpp"
#include "shear-bond-fracture/fn/EvaluateShearBondLoading.hpp"
#include "ultramafic-fracture/constant/UltramaficShearFractureReference.hpp"
#include "vertical-drop/fn/EvaluateVerticalDrop.hpp"

namespace derivean::application {

void startSurfaceDropTrial(SurfaceDropTrial& trial, double gravityMetersPerSecondSquared) noexcept {
    using namespace simulation::ultramaficFracture;
    if (!trial.siteFractureAgeSeconds || trial.falling) return;
    const auto release = simulation::verticalDrop::evaluateVerticalDrop(surfaceDropVoxelMassKilograms,
        surfaceDropClearanceMeters, gravityMetersPerSecondSquared, 0.0);
    if (!release) return;
    const auto weight = simulation::elasticShear::evaluateSimpleShear({surfaceDropVoxelWidthMeters,
        surfaceDropBondAreaSquareMeters, untreatedShearModulusPascals, surfaceDropVoxelMassKilograms * gravityMetersPerSecondSquared});
    const auto fracture = simulation::shearBondFracture::evaluateShearBondLoading(surfaceDropVoxelWidthMeters,
        surfaceDropVoxelWidthMeters, surfaceDropBondAreaSquareMeters,
        untreatedShearModulusPascals, untreatedShearFractureEnergyJoulesPerSquareMeter);
    if (!weight || !fracture || fracture->fractureWorkJoules <= weight->elasticEnergyJoules) return;
    // The quasistatic release pays off the idealized bond before gravity accelerates the block.
    trial = {trial.siteFractureAgeSeconds, *release, 0.0,
        weight->elasticEnergyJoules, fracture->appliedWorkJoules - weight->elasticEnergyJoules,
        fracture->fractureWorkJoules, true};
}

bool advanceSurfaceDropTrial(SurfaceDropTrial& trial, double frameSeconds, double gravityMetersPerSecondSquared) noexcept {
    if (!trial.falling) return false;
    const double nextSeconds = trial.elapsedSeconds + frameSeconds;
    const auto fall = simulation::verticalDrop::evaluateVerticalDrop(surfaceDropVoxelMassKilograms, surfaceDropClearanceMeters,
        gravityMetersPerSecondSquared, nextSeconds);
    if (!fall) return false;
    trial.elapsedSeconds = nextSeconds;
    trial.fall = *fall;
    trial.falling = !fall->landed;
    return true;
}

void placeSurfaceDropTrial(const SurfaceDropTrial& trial, engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    if (!trial.siteFractureAgeSeconds) {
        relief.dropPlacement.reset();
        return;
    }
    // Six cells west of the shear fixture keep the two test inventories disjoint.
    relief.dropPlacement = engine::surfaceExplorer::SurfaceDropPlacement{
        {-6, relief.columnWidthCells / 2 - 1}, trial.fall.landed ? 0 : 1};
}

} // namespace derivean::application
