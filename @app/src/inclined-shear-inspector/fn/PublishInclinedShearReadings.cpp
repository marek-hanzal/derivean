#include "inclined-shear-inspector/fn/PublishInclinedShearReadings.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"

namespace derivean::application::ui {

void publishInclinedShearReadings(Rml::ElementDocument& document,
    const simulation::inclinedShearRelease::InclinedShearResponse& response,
    const simulation::elastoplasticShear::ElastoplasticShearReadings& layer) {
    setDocumentElementNumber(document, "inclined-shear-elapsed", "%.3f ms", response.elapsedSeconds * 1000.0);
    setDocumentElementNumber(document, "inclined-shear-travel", "%.3f µm", layer.totalDisplacementMeters * 1e6);
    setDocumentElementNumber(document, "inclined-shear-height-drop", "%.3f µm", response.heightDropMeters * 1e6);
    setDocumentElementNumber(document, "inclined-shear-permanent", "%.3f µm", response.layer.plasticDisplacementMeters * 1e6);
    setDocumentElementNumber(document, "inclined-shear-speed", "%.3f mm/s", response.speedAlongSlopeMetersPerSecond * 1000.0);
    setDocumentElementNumber(document, "inclined-shear-gravity-force", "%.3f kN", response.gravityForceAlongSlopeNewtons / 1000.0);
    setDocumentElementNumber(document, "inclined-shear-reaction", "%.3f kN", layer.tangentialForceNewtons / 1000.0);
    setDocumentElementNumber(document, "inclined-shear-gravity-work", "%.3f mJ", response.gravityWorkJoules * 1000.0);
    setDocumentElementNumber(document, "inclined-shear-kinetic-energy", "%.3f mJ", response.kineticEnergyJoules * 1000.0);
    setDocumentElementNumber(document, "inclined-shear-elastic-energy", "%.3f mJ", layer.elasticEnergyJoules * 1000.0);
    setDocumentElementNumber(document, "inclined-shear-plastic-work", "%.3f mJ", response.layer.accumulatedPlasticWorkJoules * 1000.0);
    setDocumentElementNumber(document, "inclined-shear-returned-work", "%.3f mJ", response.workReturnedToFixtureJoules * 1000.0);
    const double residual = response.gravityWorkJoules - (response.kineticEnergyJoules + layer.elasticEnergyJoules +
        response.layer.accumulatedPlasticWorkJoules + response.workReturnedToFixtureJoules);
    setDocumentElementNumber(document, "inclined-shear-energy-residual", "%+.2e J", residual);
}

} // namespace derivean::application::ui
