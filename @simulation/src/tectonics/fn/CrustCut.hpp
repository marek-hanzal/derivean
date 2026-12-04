#pragma once

#include <cstddef>
#include <span>

namespace derivean::tectonics {

struct CrustState;
struct TectonicsState;

struct SurfaceCut {
    double felsic{}; // m³ of source rock, used for transported sediment
    double basalt{};
    double water{};  // m³ of liquid equivalent released from the removed rock
    double volume{}; // actual geometric m³ removed from the column
};

struct RockBudgetInput {
    const CrustState& crust;
    const TectonicsState& tectonics;
    double initialFelsic{};
    double initialBasalt{};
    double interiorFelsic{};
    double interiorBasalt{};
    double liveVolcanicFelsic{};
    double liveVolcanicBasalt{};
    double felsicFromBasalt{};
};

// The caller deposits the sediment and reconciles the water ledger after all cuts.
SurfaceCut cutSurface(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume);
SurfaceCut cutCover(CrustState& crust, std::size_t cell, double volume);
SurfaceCut cutBedrock(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const CrustState& crust, std::size_t cell);
double granuliteVolume(double basaltEquivalentM3);
double residueVolume(double basaltEquivalentM3);

// Returns relative mass conservation error across felsic + sediment + basalt + mantle reservoirs.
double rockBudgetError(const RockBudgetInput& input);

} // namespace derivean::tectonics
