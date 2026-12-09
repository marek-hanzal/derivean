#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "planet-surface-shear/schema/SurfaceShearTrial.hpp"
#include "rigid-bond/fn/ComputeRigidBondForce.hpp"
#include "surface-shear-fixture/fn/CountSurfaceShearTravelCells.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"
#include "ui/binding/fn/SetDocumentElementText.hpp"
#include "viscous-momentum-exchange/fn/ComputeViscousCoupling.hpp"

namespace derivean::application::ui {

bool DiagnosticHud::initializeSurfaceShearControls() {
    if (!document_) return false;
    auto controls = std::make_unique<SurfaceShearControls>();
    if (!controls->attach(*document_)) return false;
    surfaceShearControls_ = std::move(controls);
    return true;
}

bool DiagnosticHud::takeSurfaceShearRunRequest() noexcept {
    return surfaceShearControls_ && surfaceShearControls_->takeRunRequest();
}

void DiagnosticHud::publishSurfaceShear(const SurfaceShearTrial& trial) {
    if (!document_ || !surfaceShearControls_) return;
    auto& document = *document_;
    const bool ready = trial.fractureAgeSeconds.has_value();
    auto* button = document.GetElementById("run-surface-shear");
    if (ready && !trial.running) button->RemoveAttribute("disabled");
    else button->SetAttribute("disabled", true);
    if (!ready) {
        setDocumentElementText(document, "surface-shear-status", "Waiting for break");
        setDocumentElementText(document, "surface-shear-travel", "—");
        setDocumentElementText(document, "surface-shear-speeds", "—");
        setDocumentElementText(document, "surface-shear-heat", "—");
        setDocumentElementText(document, "surface-shear-bond-force", "—");
        return;
    }
    setDocumentElementText(document, "surface-shear-status", trial.running ? "Running" : trial.elapsedSeconds > 0.0 ? "Complete" : "Ready");
    const auto& travel = trial.travel;
    char displacement[64];
    const int occupiedSteps = engine::surfaceExplorer::countSurfaceShearTravelCells(travel.secondDisplacementMeters);
    std::snprintf(displacement, sizeof(displacement), "%+d (%+.3f m)", occupiedSteps,
        occupiedSteps * engine::surfaceExplorer::shearSpecimenWidthMeters);
    setDocumentElementText(document, "surface-shear-travel", displacement);
    const double specimenSpeed = travel.momentum.secondMomentumKilogramMetersPerSecond / surfaceShearFace.secondMassKilograms;
    const double carrierSpeed = travel.momentum.firstMomentumKilogramMetersPerSecond / surfaceShearFace.firstMassKilograms;
    char speeds[64];
    std::snprintf(speeds, sizeof(speeds), "%.3f / %.3f m/s", specimenSpeed, carrierSpeed);
    setDocumentElementText(document, "surface-shear-speeds", speeds);
    setDocumentElementNumber(document, "surface-shear-heat", "%.3f mJ", 1000.0 * travel.momentum.accumulatedHeatJoules);
    const double meltForceNewtons = simulation::viscousMomentumExchange::computeViscousCouplingKilogramsPerSecond(surfaceShearFace) *
        (carrierSpeed - specimenSpeed);
    const double bondForceNewtons = simulation::rigidBond::computeRigidBondForceNewtons(meltForceNewtons,
        surfaceShearVoxelMassKilograms, surfaceShearFace.secondMassKilograms - surfaceShearVoxelMassKilograms);
    char forces[64];
    std::snprintf(forces, sizeof(forces), "%.3f / %.3f mN", 1000.0 * meltForceNewtons, 1000.0 * bondForceNewtons);
    setDocumentElementText(document, "surface-shear-bond-force", forces);
}

} // namespace derivean::application::ui
