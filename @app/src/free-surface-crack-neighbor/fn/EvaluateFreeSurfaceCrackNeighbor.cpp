#include "free-surface-crack-neighbor/fn/EvaluateFreeSurfaceCrackNeighbor.hpp"

#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "crack-bridge-tension/fn/EvaluateLocalCrackBridgeSection.hpp"
#include "crack-neighbor-opening/fn/EvaluateCrackNeighborOpening.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"

namespace derivean::application::freeSurfaceCrackNeighbor {

std::optional<simulation::crackNeighborOpening::CrackNeighborOpening> evaluateFreeSurfaceCrackNeighbor(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double bondedBridgeAreaSquareMeters,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint,
    const simulation::crackBridgeRupture::CrackBridgeRuptureEvent& rupture) noexcept {
    using namespace simulation::crackBridgeTension;
    const auto bridge = evaluateLocalCrackBridgeSection(bondedBridgeAreaSquareMeters,
        annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter, annealedGlassBridgeTensileStrengthPascals);
    if (!bridge || trial.faces.empty()) return std::nullopt;

    // The parallel strip has the same half-width and frozen thickness across from the western cut.
    return simulation::crackNeighborOpening::evaluateCrackNeighborOpening(
        rupture, restraint.connectorStiffnessNewtonsPerMeter, bridge->stiffnessNewtonsPerMeter,
        trial.faces.front().areaSquareMeters, simulation::postImpact::olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter);
}

} // namespace derivean::application::freeSurfaceCrackNeighbor
