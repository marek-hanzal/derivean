#pragma once

namespace derivean::simulation::columnImpacts {

// Non-escaping ground-side thermalized kinetic energy partitioned after deducting mechanical atmospheric escape work.
struct GroundThermalizedEnergyPartition {
    double totalGroundThermalizedJoules = 0.0;
    double netShockThermalEnergyJoules = 0.0;
    double netSeismicRadiatedEnergyJoules = 0.0;
    double netEjectaAndExcavationEnergyJoules = 0.0;
};

} // namespace derivean::simulation::columnImpacts
