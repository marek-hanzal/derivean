#pragma once

namespace derivean::simulation::columnErosion::detail {

// Conserved fluvial sediment mass, enthalpy, lithology, and carbonate packet routed between columns.
struct FluvialSedimentPacket {
    double basaltKilograms = 0.0;
    double felsicKilograms = 0.0;
    double energyJoules = 0.0;
    double coarseKilograms = 0.0;
    double fineKilograms = 0.0;
    double soilKilograms = 0.0;
    double carbonateKilograms = 0.0;

    [[nodiscard]] bool hasAnyMassOrEnergy() const noexcept {
        return basaltKilograms > 0.0 || felsicKilograms > 0.0 || energyJoules > 0.0 || carbonateKilograms > 0.0;
    }
};

} // namespace derivean::simulation::columnErosion::detail
