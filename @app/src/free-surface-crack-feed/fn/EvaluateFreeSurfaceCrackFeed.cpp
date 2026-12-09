#include "free-surface-crack-feed/fn/EvaluateFreeSurfaceCrackFeed.hpp"

#include "crack-bridge-rupture/fn/EvaluateCrackBridgeRupture.hpp"
#include "crack-bridge-tension/constant/AnnealedGlassBridgeReference.hpp"
#include "crack-bridge-tension/fn/EvaluateCrackBridgeTension.hpp"
#include "crack-feed/fn/EvaluateCrackFeed.hpp"
#include "free-surface-crack-feed/constant/FreeSurfaceCrackFeedFixture.hpp"
#include "material/fn/MaterialCatalog.hpp"

namespace derivean::application::freeSurfaceCrackFeed {

std::optional<simulation::crackFeed::CrackFeed> evaluateFreeSurfaceCrackFeed(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, double ageSeconds) noexcept {
    if (trial.faces.empty()) return std::nullopt;

    // The captured sections are ordered west to east. Feed only the first cut.
    const auto& face = trial.faces.front();
    using namespace freeSurfaceLab;
    using namespace simulation::material;
    const double density = channelGeometry.densityKilogramsPerCubicMeter;
    const simulation::crackFeed::CrackFeedGeometry geometry{
        .apertureMeters = trial.apertureMeters,
        .inletLengthMeters = inletLengthMeters,
        .slotLengthMeters = slotLengthMeters,
        .slotWallHeightMeters = face.areaSquareMeters / slotLengthMeters,
        .wallTemperatureKelvin = face.wallTemperatureKelvin,
        .pressureDropPascals = density * channelGeometry.gravityMetersPerSecondSquared * channelGeometry.referenceDepthMeters,
        .liquidViscosityPascalSeconds = computeDynamicViscosityPascalSeconds(
            makeMoltenMaterial(MaterialIdentifier::Peridotite), channelMaterial.phase.liquidusKelvin),
    };
    const double feedKilograms = density * geometry.apertureMeters * geometry.slotWallHeightMeters *
        (geometry.inletLengthMeters + geometry.slotLengthMeters);
    return simulation::crackFeed::evaluateCrackFeed(geometry, feedKilograms, ageSeconds, columnProperties);
}

std::optional<simulation::crackBridgeTension::CrackBridgeTension> evaluateFreeSurfaceCrackFeedProof(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, const simulation::crackFeed::CrackFeed& feed) noexcept {
    using namespace simulation::crackBridgeTension;
    // The dry opening of each cut doubles between the halfway placement and the old proof target.
    return evaluateLocalCrackBridgeTension(feed.bondedAreaSquareMeters, annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter,
        annealedGlassBridgeTensileStrengthPascals, trial.apertureMeters);
}

std::optional<simulation::crackBridgeRupture::CrackBridgeRupture> evaluateFreeSurfaceCrackFeedRupture(
    const freeSurfaceCrackFill::FreeSurfaceCrackFill& trial, const simulation::crackFeed::CrackFeed& feed,
    const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint) noexcept {
    using namespace simulation::crackBridgeTension;
    return simulation::crackBridgeRupture::evaluateCrackBridgeRupture(
        restraint.connectorStiffnessNewtonsPerMeter, restraint.stripStiffnessNewtonsPerMeter,
        feed.bondedAreaSquareMeters, annealedGlassBridgeStiffnessPerAreaNewtonsPerCubicMeter,
        annealedGlassBridgeTensileStrengthPascals, trial.proofDisplacementMeters);
}

} // namespace derivean::application::freeSurfaceCrackFeed
