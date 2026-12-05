#pragma once

#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"

namespace derivean::petrology {

// Athy (1930) and Sclater & Christie (1980, Table 2a, North Sea Central Graben)
// exponential porosity-depth compaction parameters (credits/planet.md).
// Fine/mixed clastics (shaly sandstone composite; mafic weathering yields clay-rich muds):
inline constexpr double ShalySandstoneSurfacePorosity = 0.56;
inline constexpr double ShalySandstoneCompactionScaleM = 1000.0 / 0.39; // 2564.10 m (c = 0.39 km^-1)
// Sandy/felsic-rich clastics (North Sea sandstone):
inline constexpr double SandstoneSurfacePorosity = 0.49;
inline constexpr double SandstoneCompactionScaleM = 1000.0 / 0.27; // 3703.70 m (c = 0.27 km^-1)
// Smooth burial diagenesis / low-grade metamorphic lithification onset depth (m).
inline constexpr double SedimentDiagenesisDepthM = 4000.0;
// Reference 4 km burial temperature (~117 C) and quartz cementation activation energy
// (Walderhaug 1996, AAPG Bull. 80(5), 731-745; credits/numerics.md).
inline constexpr double SedimentDiagenesisRefKelvin = 390.0;
inline constexpr double QuartzCementActivationJ = 61'000.0;

struct SedimentCompactionParams {
    double surfacePorosity{};
    double compactionScaleM{};
    double grainDensityKgM3{};
};

struct CompactedSediment {
    double compactedThicknessM{};
    double poreHeightM{};
    double meanPorosity{};
    double bulkDensityKgM3{};
    double solidMassKgM2{};
    double poreWaterMassKgM2{};
};

// Lithology-weighted Athy (1930) / Sclater & Christie (1980) compaction parameters
// for a felsic + basaltic solid-grain sediment mixture.
SedimentCompactionParams sedimentCompactionParams(double felsicSolidM, double basaltSolidM);

// Local Athy (1930) porosity phi(z) = phi_0 * exp(-z / z_c) at burial depth z >= 0.
double sedimentPorosityAtDepth(double depthM, double surfacePorosity, double compactionScaleM);

// Local bulk density rho(z) = (1 - phi(z)) * rho_g + phi(z) * rho_f at burial depth z >= 0.
double sedimentLocalBulkDensityKgM3(double depthM, const SedimentCompactionParams& params,
                                    double poreFluidDensityKgM3 = physics::LiquidEquivalentDensity);

// Solve the exact monotone Athy / Sclater & Christie (1980) compaction integral
//   h_s = h_comp - phi_0 * z_c * (1 - exp(-h_comp / z_c))
// via cancellation-free expm1 + Newton-Raphson (< 1e-13 m accuracy), conserving
// solid-grain mass to machine precision.
CompactedSediment compactSedimentColumn(double solidThicknessM, const SedimentCompactionParams& params,
                                        double poreFluidDensityKgM3 = physics::LiquidEquivalentDensity);

// Lithology-blended convenience overload taking solid-grain felsic and basaltic sediment thicknesses.
CompactedSediment compactSedimentColumn(double felsicSolidM, double basaltSolidM,
                                        double poreFluidDensityKgM3 = physics::LiquidEquivalentDensity);

// Smooth C1 diagenetic lithification fraction over `seconds` for sediment buried deeper
// than SedimentDiagenesisDepthM (4000 m), with Walderhaug (1996) Arrhenius temperature
// kinetics at `burialKelvin` and exact analytical substep invariance. When `surfacePorosity > 0`,
// integrates exact Athy solid-grain excess thickness below 4000 m so solid-column substeps match exactly.
double sedimentDiagenesisShare(double compactedThicknessM, double compactionScaleM,
                               double thermalDiffusivityM2S, double seconds,
                               double burialKelvin = SedimentDiagenesisRefKelvin,
                               double surfacePorosity = 0.0);

} // namespace derivean::petrology
