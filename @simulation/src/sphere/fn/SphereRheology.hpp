#pragma once

#include "sphere/fn/SphereColumnLoad.hpp"

#include <cstdint>
#include <memory>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::sim {
struct LidHeat;
struct SphereRheologyWorkspace;

struct SphereRheologyWorkspaceDeleter {
    void operator()(SphereRheologyWorkspace* ws) const noexcept;
};
using SphereRheologyWorkspacePtr = std::unique_ptr<SphereRheologyWorkspace, SphereRheologyWorkspaceDeleter>;

struct LidFlow {
    std::vector<double> flux; // m²/yr, positive from IcoEdge::left to IcoEdge::right
    std::vector<double> compression; // N/m of available normal compression at a closed contact
    std::vector<double> localizedClosing; // m/yr of excess plastic shortening localized on each edge
    std::vector<double> localizedOpening; // m/yr of excess plastic extension on planets with continental crust (>= 10 km felsic), empty otherwise
    std::vector<uint8_t> openedCells; // throughgoing mechanical attachments break during an open phase
    std::vector<SphereColumnLoad> columnLoads; // cached per-cell column loads for substep 0 subduction
};

// Allocates a reusable rheology + GMG-PCG workspace bound to the caller's lifetime (zero thread_local RAM).
SphereRheologyWorkspacePtr makeSphereRheologyWorkspace();

// Diagnostic motion, transport and contact compression from the same force balance.
void solveSphereRheology(planet::Planet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers,
                         LidFlow& flow, SphereRheologyWorkspace* ws = nullptr);
LidFlow solveSphereRheology(planet::Planet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers);

} // namespace derivean::sim
