#pragma once

namespace derivean::simulation::columnTectonics {

// Interleaved mutable per-edge visco-plastic Picard iteration state updated in a single contiguous cache stream.
struct PicardPlateEdgeState {
    double effectiveViscosityPascalSeconds = 0.0;
    double logEffectiveViscosity = 0.0;
    double normalStrainWeight = 1.0;
    double convergentTrenchFactor = 0.0;
    double convergentThickeningWeight = 1.0;
    double previousResidualLog = 0.0;
    double previousStepLog = 0.0;
    double logViscosityAtLastPreconditionerBuild = 0.0;
    double logViscosityAtLastTopologyBuild = 0.0;
};

} // namespace derivean::simulation::columnTectonics
