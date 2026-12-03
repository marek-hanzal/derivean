#pragma once

#include "geometry/type/Vec3.hpp"

namespace derivean::astronomy {

// Authoritative OVATION Prime (Newell et al. 2009) geomagnetic aurora state at one instant.
// Driven deterministically by planet seed (magnetic dipole orientation & solar-cycle phase),
// S2 solar position, and deep-time planet age (atmospheric O2/N2 composition across geological eras).
struct AuroraState {
    geometry::Vec3 dipoleNorthEcef;      // unit vector of planet's magnetic north dipole pole in ECEF
    double solarWindKmS{};     // v_sw (km/s, ~320 quiet .. ~1250 G5 CME storm)
    double imfBtNt{};          // transverse interplanetary magnetic field B_T (nT)
    double clockAngleRad{};    // IMF clock angle theta_c (rad; pi = purely southward B_z < 0)
    double newellCoupling{};   // dPhi_MP/dt = v^(4/3) * B_T^(2/3) * sin^(8/3)(theta_c / 2)
    double kp{};               // geomagnetic storm index [0 .. 9]
    double ovalLatRad{};       // midnight-sector auroral oval centre geomagnetic latitude (rad)
    double ovalWidthRad{};     // geomagnetic latitude half-width (rad)
    double intensity{};        // normalized precipitating electron energy flux [0 .. 3.5]
    double electronEnergyKeV{};// characteristic precipitating electron energy (keV; >4 keV excites <100 km pink N2)
    double oxygenShare{};      // [0 .. 1] atmospheric O2 availability (rises after Great Oxidation Event ~2.4 Ga)
    double nitrogenShare{};    // [0 .. 1] atmospheric N2 emission share
    double localIntensity{};   // [0 .. 3+] auroral intensity overhead at observer's geomagnetic lat & MLT
};

} // namespace derivean::astronomy
