#pragma once

#include "crustal-tectonics/schema/TectonicColumnDiagnostics.hpp"
#include "crustal-tectonics/schema/TectonicsLedger.hpp"

#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalTectonics {

struct TectonicSurfaceState {
    std::uint64_t revision = 0U;
    std::vector<TectonicColumnDiagnostics> columns;
    TectonicsLedger ledger{};

    bool operator==(const TectonicSurfaceState&) const = default;
};

} // namespace derivean::simulation::crustalTectonics
