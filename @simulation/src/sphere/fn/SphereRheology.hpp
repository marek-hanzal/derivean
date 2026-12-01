#pragma once

#include <cstdint>
#include <vector>

namespace derivean::sim {

class Workers;
struct SpherePlanet;
struct LidHeat;

struct LidFlow {
    std::vector<double> flux; // m²/yr, positive from IcoEdge::left to IcoEdge::right
    std::vector<double> compression; // N/m of available normal compression at a closed contact
    std::vector<double> localizedClosing; // m/yr of excess plastic shortening localized on each edge
    std::vector<uint8_t> openedCells; // throughgoing mechanical attachments break during an open phase
};

// Diagnostic motion, transport and contact compression from the same force balance.
LidFlow solveSphereRheology(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers);

} // namespace derivean::sim
