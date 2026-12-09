#pragma once

namespace derivean::simulation::thermalLoadTransfer {

struct ThermalStripRestraint {
    double connectorStiffnessNewtonsPerMeter = 0.0;
    double stripStiffnessNewtonsPerMeter = 0.0;
    double restrainedContractionMeters = 0.0;
};

} // namespace derivean::simulation::thermalLoadTransfer
