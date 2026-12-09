#include "ui/service/DiagnosticHud.hpp"

#include "planet-surface-shear/constant/SurfaceShearFixture.hpp"
#include "planet-surface-shear/fn/AdvanceSurfaceShearTrial.hpp"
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

std::optional<SurfaceShearRun> DiagnosticHud::takeSurfaceShearRunRequest() noexcept {
    if (!surfaceShearControls_) return std::nullopt;
    return surfaceShearControls_->takeRunRequest();
}

void DiagnosticHud::publishSurfaceShear(const SurfaceShearTrial& trial) {
    if (!document_ || !surfaceShearControls_) return;
    auto& document = *document_;
    const bool ready = trial.fractureAgeSeconds.has_value();
    for (const char* identifier : {"run-surface-shear", "load-surface-shear-bond"}) {
        auto* button = document.GetElementById(identifier);
        if (ready && !trial.running) button->RemoveAttribute("disabled");
        else button->SetAttribute("disabled", true);
    }
    if (!ready) {
        setDocumentElementText(document, "surface-shear-status", "Waiting for break");
        setDocumentElementText(document, "surface-shear-travel", "—");
        setDocumentElementText(document, "surface-shear-speeds", "—");
        setDocumentElementText(document, "surface-shear-heat", "—");
        setDocumentElementText(document, "surface-shear-bond-state", "—");
        setDocumentElementText(document, "surface-shear-bond-force", "—");
        setDocumentElementText(document, "surface-shear-fracture-work", "—");
        return;
    }
    setDocumentElementText(document, "surface-shear-status", trial.running ? "Running" : trial.elapsedSeconds > 0.0 ? "Complete" : "Ready");
    const auto& travel = trial.travel;
    const bool broken = trial.bond.fractureWorkJoules > 0.0;
    setDocumentElementText(document, "surface-shear-bond-state", broken ? "Broken" : "Intact");
    setDocumentElementNumber(document, "surface-shear-fracture-work", "%.3f J", trial.bond.fractureWorkJoules);
    char displacement[64];
    const auto countCells = engine::surfaceExplorer::countSurfaceShearTravelCells;
    std::snprintf(displacement, sizeof(displacement), "%+d / %+d", countCells(travel.secondDisplacementMeters),
        countCells(trial.followerDisplacementMeters));
    setDocumentElementText(document, "surface-shear-travel", displacement);
    const auto face = readSurfaceShearFace(trial);
    const double drivenSpeed = travel.momentum.secondMomentumKilogramMetersPerSecond / face.secondMassKilograms;
    const double followerSpeed = broken ? trial.freeFollowerMomentumKilogramMetersPerSecond / surfaceShearVoxelMassKilograms : drivenSpeed;
    const double carrierSpeed = travel.momentum.firstMomentumKilogramMetersPerSecond / face.firstMassKilograms;
    char speeds[64];
    std::snprintf(speeds, sizeof(speeds), "%.3f / %.3f m/s", drivenSpeed, followerSpeed);
    setDocumentElementText(document, "surface-shear-speeds", speeds);
    setDocumentElementNumber(document, "surface-shear-heat", "%.3f mJ", 1000.0 * travel.momentum.accumulatedHeatJoules);
    const double meltForceNewtons = simulation::viscousMomentumExchange::computeViscousCouplingKilogramsPerSecond(face) *
        (carrierSpeed - drivenSpeed);
    const double bondForceNewtons = broken ? 0.0 : simulation::rigidBond::computeRigidBondForceNewtons(meltForceNewtons,
        surfaceShearVoxelMassKilograms, surfaceShearVoxelMassKilograms);
    char forces[64];
    std::snprintf(forces, sizeof(forces), "%.3f / %.3f mN", 1000.0 * meltForceNewtons, 1000.0 * bondForceNewtons);
    setDocumentElementText(document, "surface-shear-bond-force", forces);
}

} // namespace derivean::application::ui
