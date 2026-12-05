#pragma once

#include <array>
#include <cstddef>
#include <span>

namespace derivean::tectonics {

struct CellFabric;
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
SurfaceCut cutSurface(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume,
                      CellFabric& fabricCell);
SurfaceCut cutCover(CrustState& crust, std::size_t cell, double volume);
// Unified top-down vertical cover slice: removes up to `volume` bulk m³ from the top of
// `fabricCell.strata` downward, debiting per-layer felsic/basalt stocks and grain classes
// from `crust` and eroding the identical solid thickness from `fabricCell.strata` atomically.
SurfaceCut cutCover(CrustState& crust, std::size_t cell, double volume, double cellArea,
                    CellFabric& fabricCell,
                    std::array<double, 4>* outFelsicGrains = nullptr,
                    std::array<double, 4>* outBasaltGrains = nullptr);
// Read-only stratigraphic profile slice for callers whose downstream stratigraphy commit
// erodes `fabricCell.strata` from the recorded SurfaceExchange; `topOffsetM` skips solid
// cover already sliced off the top earlier in the same step.
SurfaceCut cutCoverProfiled(CrustState& crust, std::size_t cell, double volume, double cellArea,
                            const CellFabric& fabricCell, double topOffsetM = 0.0,
                            std::array<double, 4>* outFelsicGrains = nullptr,
                            std::array<double, 4>* outBasaltGrains = nullptr);
SurfaceCut cutBedrock(CrustState& crust, std::span<const double> cellArea, std::size_t cell, double volume);
double sedimentVolume(double felsic, double basalt);
double sedimentVolume(const CrustState& crust, std::size_t cell);
double granuliteVolume(double basaltEquivalentM3);
double residueVolume(double basaltEquivalentM3);

// Returns relative mass conservation error across felsic + sediment + basalt + mantle reservoirs.
double rockBudgetError(const RockBudgetInput& input);

} // namespace derivean::tectonics
