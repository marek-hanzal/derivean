#pragma once

#include "elastic-shear/schema/SimpleShearResponse.hpp"
#include "ui/binding/fn/SetDocumentElementNumber.hpp"

namespace derivean::application::ui {

inline void publishFluidShearReadings(Rml::ElementDocument& document,
    const simulation::elasticShear::SimpleShearResponse& elastic, double forceNewtons, double tractionPascals,
    double inputPowerWatts, double viscousHeatingWatts) {
    setDocumentElementNumber(document, "sample-tangential-force", "%.3f N", forceNewtons);
    setDocumentElementNumber(document, "sample-stress", "%.0f Pa", tractionPascals);
    setDocumentElementNumber(document, "sample-strain", "%.2f nε", elastic.shearStrain * 1e9);
    setDocumentElementNumber(document, "sample-displacement", "%.4f nm", elastic.lateralDisplacementMeters * 1e9);
    setDocumentElementNumber(document, "sample-elastic-energy", "%.3f pJ", elastic.elasticEnergyJoules * 1e12);
    setDocumentElementNumber(document, "sample-input-power", "%.3f mW", inputPowerWatts * 1e3);
    setDocumentElementNumber(document, "sample-viscous-heating", "%.3f mW", viscousHeatingWatts * 1e3);
    setDocumentElementNumber(document, "sample-power-residual", "%+.2e W", inputPowerWatts - viscousHeatingWatts);
}

} // namespace derivean::application::ui
