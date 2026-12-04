#pragma once

#include "petrology/fn/SedimentCompaction.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <cstddef>

namespace derivean::tectonics {

struct SinkingLoad {
    double sedimentShare{}; // each sinking layer's fraction inside the conductive lid
    double basaltShare{};
    double residueShare{};
    double sedimentExcessKgM2{};    // Athy-compacted attached sediment excess mass (kg/m², negative = buoyant)
    double excessKgM2{};            // attached sinking layers and cold root relative to displaced mantle (surface densities)
    double wholeColumnExcessKgM2{}; // excessKgM2 including buoyant felsic cap resistance to underthrusting (Cloos 1993)
    double thermalExcessKgM2{};     // component of excess carried by the cold mantle root
    double eclogiteExcessKgM2{};    // deep subduction excess mass after basalt -> eclogite densification
    bool continental{};             // buoyant felsic crust that resists subduction (Cloos 1993)
};

struct ColumnLoad {
    double crustM;
    double airyM;              // m relative to background mantle at the same pressure
    double potential;          // J/m² relative to a mantle column of the same mass
    double restoringPotential; // J/m² positive crustal thickening stiffness ∂G/∂ln(h_c)
    double sinkingLidM;        // m of conductive lid attached to sinking layers
    double basaltBaseM;        // depth to the base of the solid basalt layer
    double basaltBaseLoadKgM2; // rock above that base, excluding air and water
    double basaltDensityKgM3;  // P-T metamorphic effective density of buried basalt (MaficReaction)
    SinkingLoad sinking;
};

double cratonShareAt(const CrustState& crust, std::size_t cell);
// Cloos (1993) Fig. 6 & Table 1 collisional-jam felsic thickness (m) balancing a mature
// oceanic plate (H_eq = 95 km, Stein & Stein 1992; h_bas = 7.1 km, White et al. 1992).
double continentalJamThicknessM(double contrastK);
// Continental crustal radiogenic heat production (W/m³) with Archean cratonic U/Th/K
// depletion (~0.42 uW/m³ in shields vs ~1.05 uW/m³ in mobile belts at 4.6 Gyr;
// Jaupart & Mareschal 2015 Table 4, credits/planet.md).
double crustalRadiogenicProductionWm3(double radScale, double cratonShare);
// Two-layer steady conductive + felsic radiogenic geotherm (Jaupart & Mareschal 2015,
// credits/planet.md): reduces identically to the linear oceanic geotherm when felsicM <= 0.
double conductiveGeothermAt(double depthM, double lidM, double felsicM,
                            double surfaceK, double lidBaseK, double radProdWm3);
// Exact inverse depth of a target isotherm on the same two-layer steady radiogenic geotherm.
double crustalIsothermDepthM(double targetK, double lidM, double felsicM,
                             double surfaceK, double lidBaseK, double radProdWm3);
// Pressure-dependent compositional density anomaly (negative = buoyant, kg/m³) of melt-depleted
// cratonic lithospheric mantle (Schutt & Lesher 2006 §5.1 [20], credits/planet.md).
double mantleRootDensityAnomalyKgM3(double meltDepletionPercent, double pressurePa);
// Athy (1930) / Sclater & Christie (1980) compacted sediment column with recorded pore water.
petrology::CompactedSediment compactedSedimentAt(const CrustState& crust, std::size_t cell, double area);
ColumnLoad columnLoadAt(const ColumnLoadView& view, std::size_t cell);
// Lightweight column-load variant for subduction substeps: omits unused GPE/restoring moments.
ColumnLoad subductionColumnAt(const ColumnLoadView& view, std::size_t cell, double lid);

} // namespace derivean::tectonics
