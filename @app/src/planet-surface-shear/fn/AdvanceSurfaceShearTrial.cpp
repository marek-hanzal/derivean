#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"

#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "shear-bond-fracture/fn/EvaluateShearBondLoading.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-shear-fixture/fn/CountSurfaceShearTravelCells.hpp"
#include "ultramafic-fracture/constant/UltramaficShearFractureReference.hpp"
#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"
#include "viscous-shear-travel/fn/EvaluateViscousShearTravel.hpp"

#include <algorithm>

namespace derivean::application {

namespace {

bool advanceAfterLoading(SurfaceShearTrial& trial, double loadingTimeSeconds, double nextSeconds) noexcept {
    using namespace simulation::viscousShearTravel;
    using namespace simulation::ultramaficFracture;
    constexpr double voxelWidth = engine::surfaceExplorer::shearSpecimenWidthMeters;
    constexpr double faceArea = voxelWidth * engine::surfaceExplorer::shearSpecimenHeightMeters;
    // Impose a displacement up to one cell. The loading rule stops at the first fracture.
    const auto bond = simulation::shearBondFracture::evaluateShearBondLoading(voxelWidth, voxelWidth, faceArea,
        untreatedShearModulusPascals, untreatedShearFractureEnergyJoulesPerSquareMeter);
    if (!bond || bond->fractureWorkJoules == 0.0) return false;
    const auto before = evaluateViscousShearTravel(surfaceShearFace, surfaceShearInitialMomentum, loadingTimeSeconds);
    if (!before) return false;
    auto mobileMomentum = before->momentum;
    const double sharedSpeed = mobileMomentum.secondMomentumKilogramMetersPerSecond / surfaceShearFace.secondMassKilograms;
    const double followerMomentum =
        (surfaceShearFace.secondMassKilograms - surfaceShearVoxelMassKilograms) * sharedSpeed;
    mobileMomentum.secondMomentumKilogramMetersPerSecond -= followerMomentum;
    auto mobileFace = surfaceShearFace;
    mobileFace.secondMassKilograms = surfaceShearVoxelMassKilograms;
    const double timeAfterLoading = nextSeconds - loadingTimeSeconds;
    auto after = evaluateViscousShearTravel(mobileFace, mobileMomentum, timeAfterLoading);
    if (!after) return false;
    after->firstDisplacementMeters += before->firstDisplacementMeters;
    after->secondDisplacementMeters += before->secondDisplacementMeters;
    trial.bond = *bond;
    trial.travel = *after;
    trial.followerDisplacementMeters = before->secondDisplacementMeters + sharedSpeed * timeAfterLoading;
    trial.freeFollowerMomentumKilogramMetersPerSecond = followerMomentum;
    return true;
}

} // namespace

SurfaceShearTrial makeSurfaceShearTrial(std::optional<double> fractureAgeSeconds) noexcept {
    return {fractureAgeSeconds, {surfaceShearInitialMomentum, 0.0, 0.0}};
}

void startSurfaceShearTrial(SurfaceShearTrial& trial, SurfaceShearRun run) noexcept {
    if (!trial.fractureAgeSeconds || trial.running) return;
    trial = makeSurfaceShearTrial(trial.fractureAgeSeconds);
    trial.run = run;
    trial.running = true;
}

simulation::viscousMomentumExchange::ViscousMomentumFace readSurfaceShearFace(const SurfaceShearTrial& trial) noexcept {
    auto face = surfaceShearFace;
    if (trial.bond.fractureWorkJoules > 0.0) face.secondMassKilograms = surfaceShearVoxelMassKilograms;
    return face;
}

bool advanceSurfaceShearTrial(SurfaceShearTrial& trial, double frameSeconds) noexcept {
    if (!trial.running) return false;
    const auto relaxation = simulation::viscousMomentumExchange::computeViscousMomentumRelaxationSeconds(surfaceShearFace);
    if (!relaxation) return false;
    const double end = surfaceShearObservedRelaxationTimes * *relaxation;
    const double next = std::min(trial.elapsedSeconds + frameSeconds, end);
    if (trial.run == SurfaceShearRun::LoadToFailure && next >= *relaxation) {
        if (!advanceAfterLoading(trial, *relaxation, next)) return false;
    } else {
        const auto travel = simulation::viscousShearTravel::evaluateViscousShearTravel(surfaceShearFace, surfaceShearInitialMomentum, next);
        if (!travel) return false;
        trial.travel = *travel;
        trial.followerDisplacementMeters = travel->secondDisplacementMeters;
    }
    trial.elapsedSeconds = next;
    trial.running = next < end;
    return true;
}

void placeSurfaceShearTrial(const SurfaceShearTrial& trial, engine::surfaceExplorer::SurfaceRelief& relief) noexcept {
    using namespace engine::surfaceExplorer;
    if (!trial.fractureAgeSeconds) {
        relief.shearPlacement.reset();
        return;
    }
    const int nearRimCell = relief.columnWidthCells / 2 - 1;
    relief.shearPlacement = SurfaceShearPlacement{{0, nearRimCell},
        countSurfaceShearTravelCells(trial.travel.firstDisplacementMeters),
        countSurfaceShearTravelCells(trial.travel.secondDisplacementMeters),
        countSurfaceShearTravelCells(trial.followerDisplacementMeters)};
}

} // namespace derivean::application
