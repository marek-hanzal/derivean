#include "plastic-shear-inspector/fn/PublishPlasticShearReadings.hpp"

#include "ui/binding/fn/SetDocumentElementNumber.hpp"

namespace derivean::application::ui {

void publishPlasticShearReadings(Rml::ElementDocument& document,
    const simulation::elastoplasticShear::ElastoplasticShearReadings& readings,
    const simulation::elastoplasticShear::ElastoplasticShearState& state) {
    setDocumentElementNumber(document, "plastic-shear-total-displacement", "%.3f µm", readings.totalDisplacementMeters * 1e6);
    setDocumentElementNumber(document, "plastic-shear-elastic-displacement", "%.3f µm", state.elasticDisplacementMeters * 1e6);
    setDocumentElementNumber(document, "plastic-shear-permanent-displacement", "%.3f µm", state.plasticDisplacementMeters * 1e6);
    setDocumentElementNumber(document, "plastic-shear-force", "%.3f kN", readings.tangentialForceNewtons / 1000.0);
    setDocumentElementNumber(document, "plastic-shear-stress", "%.2f MPa", readings.shearStressPascals / 1e6);
    setDocumentElementNumber(document, "plastic-shear-elastic-energy", "%.3f mJ", readings.elasticEnergyJoules * 1000.0);
    setDocumentElementNumber(document, "plastic-shear-irreversible-work", "%.3f mJ", state.accumulatedPlasticWorkJoules * 1000.0);
    setDocumentElementNumber(document, "plastic-shear-boundary-work", "%.3f mJ", state.accumulatedBoundaryWorkJoules * 1000.0);
    const double balance = (state.accumulatedBoundaryWorkJoules - state.accumulatedPlasticWorkJoules) - readings.elasticEnergyJoules;
    setDocumentElementNumber(document, "plastic-shear-work-residual", "%+.2e J", balance);
}

} // namespace derivean::application::ui
