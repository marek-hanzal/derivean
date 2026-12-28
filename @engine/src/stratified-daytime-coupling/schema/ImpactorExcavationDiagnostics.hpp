#pragma once

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Excavation, rim-deposition, and escape telemetry emitted by one impactor excavation stage.
struct ImpactorExcavationDiagnostics {
    std::uint64_t excavatedColumnCount = 0U;
    std::uint64_t rimDepositColumnCount = 0U;
    double excavatedSolidMassKilograms = 0.0;
    double depositedRimSolidMassKilograms = 0.0;
    double escapedSolidMassKilograms = 0.0;
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
