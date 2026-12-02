#pragma once

#include <cstddef>

namespace derivean::sim {

struct SpherePlanet;

struct SphereSinkingLoad {
    double sedimentShare{}; // each sinking layer's fraction inside the conductive lid
    double basaltShare{};
    double residueShare{};
    double excessKgM2{};    // attached sinking layers and cold root relative to displaced mantle (surface densities)
    double wholeColumnExcessKgM2{}; // excessKgM2 including buoyant felsic cap resistance to underthrusting (Cloos 1993)
    double thermalExcessKgM2{}; // component of excess carried by the cold mantle root
    double eclogiteExcessKgM2{}; // deep subduction excess mass after basalt -> eclogite densification
    bool continental{};     // buoyant felsic crust that resists subduction (Cloos 1993)
};

struct SphereColumnLoad {
    double crustM;
    double airyM;              // m relative to background mantle at the same pressure
    double potential;          // J/m² relative to a mantle column of the same mass
    double restoringPotential; // J/m² positive crustal thickening stiffness ∂G/∂ln(h_c)
    double sinkingLidM;        // m of conductive lid attached to sinking layers
    double basaltBaseM;        // depth to the base of the solid basalt layer
    double basaltBaseLoadKgM2; // rock above that base, excluding air and water
    double basaltDensityKgM3;  // metamorphic effective density of buried basalt (Ito & Kennedy 1971)
    SphereSinkingLoad sinking;
};

double cratonShareAt(const SpherePlanet& planet, std::size_t cell);
// Pressure-dependent compositional density anomaly (negative = buoyant, kg/m³) of melt-depleted
// cratonic lithospheric mantle (Schutt & Lesher 2006 §5.1 [20], credits/planet.md).
double mantleRootDensityAnomalyKgM3(double meltDepletionPercent, double pressurePa);
SphereColumnLoad sphereColumnLoadAt(const SpherePlanet& planet, std::size_t cell);
// Lightweight column-load variant for subduction substeps: omits unused GPE/restoring moments.
SphereColumnLoad sphereSubductionColumnAt(const SpherePlanet& planet, std::size_t cell, double lid);

} // namespace derivean::sim
