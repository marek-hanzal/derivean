#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"

#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-shear-fixture/fn/CountSurfaceShearTravelCells.hpp"
#include "viscous-momentum-exchange/fn/AdvanceViscousMomentum.hpp"
#include "viscous-shear-travel/fn/EvaluateViscousShearTravel.hpp"

#include <algorithm>

namespace derivean::application {

SurfaceShearTrial makeSurfaceShearTrial(std::optional<double> fractureAgeSeconds) noexcept {
    return {fractureAgeSeconds, {surfaceShearInitialMomentum, 0.0, 0.0}};
}

bool advanceSurfaceShearTrial(SurfaceShearTrial& trial, double frameSeconds) noexcept {
    if (!trial.running) return false;
    const auto relaxation = simulation::viscousMomentumExchange::computeViscousMomentumRelaxationSeconds(surfaceShearFace);
    if (!relaxation) return false;
    const double end = surfaceShearObservedRelaxationTimes * *relaxation;
    const double next = std::min(trial.elapsedSeconds + frameSeconds, end);
    const auto travel = simulation::viscousShearTravel::evaluateViscousShearTravel(surfaceShearFace, surfaceShearInitialMomentum, next);
    if (!travel) return false;
    trial.travel = *travel;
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
        countSurfaceShearTravelCells(trial.travel.secondDisplacementMeters)};
}

} // namespace derivean::application
