#include "free-surface-neighbor-edge-crack/fn/EvaluateFreeSurfaceNeighborEdgeCracks.hpp"

#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "crack-bridge-tension/fn/EvaluateLocalCrackBridgeSection.hpp"
#include "crack-tip-bridge-transfer/fn/EvaluateCrackTipBridgeTransfer.hpp"
#include "edge-crack-tension/fn/EvaluateTensileEdgeCrack.hpp"
#include "free-surface-crack-feed/constant/FreeSurfaceCrackFeedFixture.hpp"
#include "silicate-elasticity/constant/ForsteriteElasticity.hpp"

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

std::array<std::optional<FreeSurfaceNeighborEdgeCrack>, preparedDepthFractions.size()> evaluateFreeSurfaceNeighborEdgeCracks(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double bondedBridgeAreaSquareMeters,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint) noexcept {
    using namespace simulation::silicateElasticity;
    using namespace simulation::edgeCrackTension;
    using namespace simulation::crackBridgeTension;
    constexpr double frontWidthMeters = freeSurfaceCrackFeed::slotLengthMeters;
    constexpr double poissonRatio = forsteritePoissonRatioAt1200Kelvin;
    constexpr double planeStrainModulus = forsteriteYoungModulusPascalsAt1200Kelvin / (1.0 - poissonRatio * poissonRatio);

    std::array<std::optional<FreeSurfaceNeighborEdgeCrack>, preparedDepthFractions.size()> results;
    const auto bridge = evaluateLocalCrackBridgeSection(bondedBridgeAreaSquareMeters,
        annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter, annealedGlassBridgeTensileStrengthPascals);
    if (!bridge || trial.faces.empty()) return results;
    const double uncrackedNeighborAtLimit = trial.placementNeighborForceNewtons +
        restraint.stripStiffnessNewtonsPerMeter * bridge->openingLimitMeters;
    const double uncrackedFrameCompliance = 1.0 / restraint.stripStiffnessNewtonsPerMeter +
        1.0 / (restraint.connectorStiffnessNewtonsPerMeter + bridge->stiffnessNewtonsPerMeter);
    for (std::size_t sample = 0; sample < preparedDepthFractions.size(); ++sample) {
        TensileEdgeCrackSpecimen specimen{
            .thicknessMeters = trial.faces.front().areaSquareMeters / frontWidthMeters,
            .frontWidthMeters = frontWidthMeters,
            .startingDepthFraction = preparedDepthFractions[sample],
            .planeStrainModulusPascals = planeStrainModulus,
            .toughnessPascalRootMeters = toughnessPascalRootMeters,
        };
        // Take the attained depth from the earlier fixed-end trial and keep it through the rupture solve.
        const auto before = evaluateRestrainedTensileEdgeCrack(specimen, uncrackedNeighborAtLimit, uncrackedFrameCompliance);
        if (!before) continue;
        specimen.startingDepthFraction = before->finalDepthFraction;
        const auto transfer = simulation::crackTipBridgeTransfer::evaluateCrackTipBridgeTransfer(
            specimen, *bridge, restraint.connectorStiffnessNewtonsPerMeter, restraint.stripStiffnessNewtonsPerMeter,
            trial.placementNeighborForceNewtons, trial.proofDisplacementMeters);
        if (transfer) results[sample] = FreeSurfaceNeighborEdgeCrack{*before, *transfer};
    }
    return results;
}

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
