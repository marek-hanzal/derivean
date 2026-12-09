#include "free-surface-crack-feed/fn/EvaluateFreeSurfaceCrackFeed.hpp"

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

} // namespace derivean::application::freeSurfaceCrackFeed
