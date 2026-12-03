#pragma once

#include "planet/type/Planet.hpp"

#include <cstddef>

namespace derivean::isostasy {

struct SurfaceCut {
    double felsic{}; // m³ of source rock, used for transported sediment
    double basalt{};
    double water{};  // m³ of liquid equivalent released from the removed rock
    double volume{}; // actual geometric m³ removed from the column
};

// The caller deposits the sediment and reconciles the water ledger after all cuts.
SurfaceCut cutSurface(planet::Planet& planet, size_t cell, double volume);
SurfaceCut cutCover(planet::Planet& planet, size_t cell, double volume);
SurfaceCut cutBedrock(planet::Planet& planet, size_t cell, double volume);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const planet::Planet& planet, size_t cell);
double residueVolume(double basaltEquivalentM3);

// Returns relative mass conservation error across felsic + sediment + basalt + mantle reservoirs.
double rockBudgetError(const planet::Planet& planet);

} // namespace derivean::isostasy
