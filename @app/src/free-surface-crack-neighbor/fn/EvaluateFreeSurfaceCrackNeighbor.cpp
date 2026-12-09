#include "free-surface-crack-neighbor/fn/EvaluateFreeSurfaceCrackNeighbor.hpp"

#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "crack-bridge-tension/fn/EvaluateLocalCrackBridgeSection.hpp"
#include "crack-neighbor-opening/fn/EvaluateCrackNeighborOpening.hpp"
#include "crack-neighbor-opening/fn/EvaluatePrestressedCrackNeighborOpening.hpp"
#include "free-surface-neighbor-edge-crack/fn/EvaluateFreeSurfaceNeighborEdgeCracks.hpp"
#include "free-surface-thermal-onset/constant/FreeSurfaceThermalStrength.hpp"
#include "post-impact-lid-bond/constant/OlivineCleavage.hpp"

namespace derivean::application::freeSurfaceCrackNeighbor {

FreeSurfaceCrackNeighbor evaluateFreeSurfaceCrackNeighbor(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double bondedBridgeAreaSquareMeters,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint,
    const simulation::crackBridgeRupture::CrackBridgeRuptureEvent& rupture) noexcept {
    using namespace simulation::crackBridgeTension;
    const auto bridge = evaluateLocalCrackBridgeSection(bondedBridgeAreaSquareMeters,
        annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter, annealedGlassBridgeTensileStrengthPascals);
    if (!bridge || trial.faces.empty()) return {};

    // The parallel strip has the same half-width and frozen thickness across from the western cut.
    using namespace simulation::crackNeighborOpening;
    const double area = trial.faces.front().areaSquareMeters;
    constexpr double singleFaceEnergy = simulation::postImpact::olivineSingleCleavageSurfaceEnergyJoulesPerSquareMeter;
    const CrackNeighborPreload preload{
        .stiffnessNewtonsPerMeter = restraint.stripStiffnessNewtonsPerMeter,
        .placementForceNewtons = trial.placementNeighborForceNewtons,
        .freePeakTensionPascals = trial.firstCutFreePeakTensionPascals,
        .tensileLimitPascals = freeSurfaceThermalOnset::upperCoolingTensileStrengthPascals,
        .cutAreaSquareMeters = area,
        .singleFaceEnergyJoulesPerSquareMeter = singleFaceEnergy,
    };
    FreeSurfaceCrackNeighbor result{
        .control = evaluateCrackNeighborOpening(rupture, restraint.connectorStiffnessNewtonsPerMeter,
            bridge->stiffnessNewtonsPerMeter, area, singleFaceEnergy),
        .prestressed = evaluatePrestressedCrackNeighborOpening(rupture, restraint.connectorStiffnessNewtonsPerMeter,
            bridge->stiffnessNewtonsPerMeter, preload),
        .edgeCracks = {},
    };
    if (result.prestressed)
        result.edgeCracks = freeSurfaceNeighborEdgeCrack::evaluateFreeSurfaceNeighborEdgeCracks(area, *result.prestressed);
    return result;
}

} // namespace derivean::application::freeSurfaceCrackNeighbor
