#pragma once

namespace derivean::simulation::columnStratigraphy {

// Global conserved outputs of one burial compaction dewatering and reactive cementation diagenesis pass.
struct StratigraphicDiagenesisResult {
    double expelledLiquidSurfaceWaterMassKilograms = 0.0;
    double expelledAtmosphericWaterVaporMassKilograms = 0.0;
    double totalPoreFluidExpelledMassKilograms = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
