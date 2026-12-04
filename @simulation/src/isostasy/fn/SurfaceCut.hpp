#pragma once

#include <cstddef>
#include <span>

namespace derivean::planet { struct Planet; }
namespace derivean::tectonics { struct CrustState; }

namespace derivean::isostasy {

struct SurfaceCut {
    double felsic{}; // m³ of source rock, used for transported sediment
    double basalt{};
    double water{};  // m³ of liquid equivalent released from the removed rock
    double volume{}; // actual geometric m³ removed from the column
};

// The caller deposits the sediment and reconciles the water ledger after all cuts.
SurfaceCut cutSurface(tectonics::CrustState& crust, std::span<const double> cellArea, size_t cell, double volume);
SurfaceCut cutSurface(planet::Planet& planet, size_t cell, double volume);
SurfaceCut cutCover(planet::Planet& planet, size_t cell, double volume);
SurfaceCut cutBedrock(planet::Planet& planet, size_t cell, double volume);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const tectonics::CrustState& crust, size_t cell);
double sedimentVolume(const planet::Planet& planet, size_t cell);
double residueVolume(double basaltEquivalentM3);

// Returns relative mass conservation error across felsic + sediment + basalt + mantle reservoirs.
double rockBudgetError(const planet::Planet& planet);

} // namespace derivean::isostasy
