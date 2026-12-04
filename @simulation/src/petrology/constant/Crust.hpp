#pragma once

#include "material/definition/Eclogite.hpp"

#include <numbers>

namespace derivean::petrology {

inline constexpr double BasaltDensity = 2990.0;        // kg/m³, shallow mafic crust
inline constexpr double MoltenDensityFactor = 0.90;    // ~10% volume expansion on fusion (Lange & Carmichael 1987)
inline constexpr double BasaltLiquidDensityKgM3 = BasaltDensity * MoltenDensityFactor; // ~2691 kg/m³
inline constexpr double FelsicDensity = 2835.0;        // kg/m³, whole continental crust mean, Christensen & Mooney (1995)
inline constexpr double AsthenosphereDensity = 3200.0; // kg/m³, hot asthenospheric mantle (~1300 °C), Lachenbruch & Morgan (1990)
inline constexpr double GarnetGranuliteDensity = 3200.0; // kg/m³, lower-crustal garnet granulite (buoyant vs mantle; Ito & Kennedy 1971; Green & Ringwood 1967)
inline constexpr double ResidualDensity = material::definition::Eclogite.density; // kg/m³, eclogite residue, Jain et al. (2019), credits/planet.md
// Extractable MORB fraction in NCFMAS-O pyrolite (Nakagawa et al. 2012, credits/planet.md).
inline constexpr double PrimordialBasaltFraction = 0.17;
// Archean cratonic peridotite melt-depletion ceiling (~30% F; Jordan 1978; Lee et al. 2011).
inline constexpr double CratonMaxDepletionPercent = 30.0;
inline constexpr double SedimentDensity = 2550.0; // kg/m³, bulk sedimentary rock
// Solid thickness carried by a representative shallow subduction channel (Lallemand et al. 2024, credits/planet.md).
inline constexpr double TrenchSedimentCapacityM = 625.0;
inline constexpr double FelsicConductivity = 2.3; // W/(m K), felsic continental crust, Jaupart & Mareschal (2015), credits/planet.md
inline constexpr double CrustalRadiogenicProductionWm3 = 1.05e-6; // W/m³, continental crust radiogenic heat at 4.6 Gyr, Jaupart et al. (2015), credits/planet.md
inline constexpr double LithosphereExpansion = 3.0e-5; // K⁻¹ shallow mantle, Parsons & Sclater (1977), credits/planet.md
inline constexpr double LithosphereYoungsModulusPa = 70.0e9; // Pa, Turcotte & Schubert (2014)
inline constexpr double LithospherePoissonRatio = 0.25;      // Turcotte & Schubert (2014)
inline constexpr double LithosphereShearModulusPa = LithosphereYoungsModulusPa
    / (2.0 * (1.0 + LithospherePoissonRatio)); // 28 GPa, G = E / (2(1 + nu)), Turcotte & Schubert (2014)
inline constexpr double LithosphereViscosity = 2.0e22; // Pa s reference viscosity for silicate rock
// Byerlee (1978), credits/planet.md: piecewise rock frictional strength
// tau = 0.85 * sigma_n' (sigma_n' < 200 MPa); tau = 50 MPa + 0.60 * sigma_n' (sigma_n' >= 200 MPa).
inline constexpr double ByerleeLowFriction = 0.85;
inline constexpr double ByerleeHighFriction = 0.60;
inline constexpr double ByerleeHighCohesionPa = 50.0e6;
// Physical fault-gouge friction floor (serpentinite/smectite phyllosilicate shear zones;
// Saffer & Tobin 2011; Gao & Wang 2014; Li & Gurnis 2024, credits/planet.md).
inline constexpr double MinFaultFriction = 0.04;
// Oceanic low-viscosity asthenospheric shear layer (~2.5e19 Pa s over 200 km -> BasalDrag = 1.25e14 Pa s/m;
// Paulson & Richards 2009; Becker 2006; Conrad & Lithgow-Bertelloni 2006, credits/planet.md).
inline constexpr double AsthenosphereViscosity = 2.5e19; // Pa s, effective steady shear layer
inline constexpr double AsthenosphereShearDepthM = 200'000.0;
inline constexpr double BasalDrag = AsthenosphereViscosity / AsthenosphereShearDepthM;
// Maximum conductive lithospheric root depth (Archean cratonic keels; Lee et al. 2011).
inline constexpr double MaxLithosphereDepthM = 300'000.0;

// Representative slab depth at the volcanic arc (Syracuse & Abers 2006), slab-mantle decoupling
// depth (Wada & Wang 2009 §4.1), and representative arc-wedge melt source depth.
inline constexpr double ArcDepthM = 100'000.0;
inline constexpr double ArcDecouplingDepthM = 70'000.0;
inline constexpr double ArcSourceDepthM = 55'000.0;

// Syracuse & Abers (2006), credits/planet.md: baseline trench-to-arc footprint geometry.
inline constexpr double SlabArcOffsetM = 227'500.0;
inline constexpr double SlabArcDepthM = ArcDepthM;
// Exact IEEE-754 hypot(SlabArcDepthM = 100 km, SlabArcOffsetM = 227.5 km).
inline constexpr double SlabArcPathM = 0x1.e55e062a166b0p+17;
inline constexpr double SlabDescent = SlabArcDepthM / SlabArcPathM;
// Lallemand, Heuret & Boutelier (2005) Table 1 & §4; Syracuse & Abers (2006), credits/planet.md:
// physical upper-mantle slab dip bounds (20° shallow/Andean to 72° steep/Mariana) and
// baseline chord dip atan2(100 km, 227.5 km) = 23.73° matching SlabArcOffsetM/SlabArcPathM.
inline constexpr double SlabMinDipRad = 20.0 * (std::numbers::pi / 180.0);
inline constexpr double SlabMaxDipRad = 72.0 * (std::numbers::pi / 180.0);
inline constexpr double SlabDefaultDipRad = 0x1.a813efa93b921p-2;

} // namespace derivean::petrology
