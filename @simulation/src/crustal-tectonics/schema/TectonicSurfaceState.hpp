#pragma once

#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct TectonicSurfaceState {
    std::uint64_t revision = 0U;
    std::vector<TectonicColumnDiagnostics> columns;
    // Authoritative 3D upper-mantle horizontal tangent velocity per L_mantle column [m/s] (exact 0.0F when
    // mantle convection is disabled on Stage 0 or Stage 1).
    std::vector<float> mantleHorizontalVelocityEastMetersPerSecond;
    std::vector<float> mantleHorizontalVelocityNorthMetersPerSecond;
    TectonicsLedger ledger{};

    bool operator==(const TectonicSurfaceState&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
