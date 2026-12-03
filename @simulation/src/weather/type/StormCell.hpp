#pragma once

#include "geometry/type/Vec3.hpp"

#include <cstdint>

namespace derivean::weather {

enum class StormKind : uint8_t {
    Hurricane,     // Warm-ocean tropical cyclone (eye, eyewall, logarithmic spiral rainbands, WISHE intensification)
    Extratropical, // Mid-latitude baroclinic comma cyclone (comma head, arcing cold front, clear dry intrusion slot)
    Supercell,     // Continental severe convective mesocyclone / tornado-spawning storm with downwind anvil
};

// Living Lagrangian mesoscale/synoptic storm vortex steered and powered by the global T42 atmosphere.
struct StormCell {
    StormKind kind{StormKind::Extratropical};
    geometry::Vec3 center{1.0, 0.0, 0.0}; // Unit ECEF position on S² at `centerTime`
    geometry::Vec3 steerVel{};            // m/s committed ECEF tangent steering velocity for smooth C0 motion (DREV-017)
    double centerTime{};                  // s atmospheric timestamp of `center`
    double radiusMax{120000.0};           // m, radius of maximum wind (eyewall / core)
    double radiusOuter{900000.0};         // m, outer envelope of spiral bands / fronts
    double maxWind{30.0};                 // m/s peak tangential speed at intensity = 1
    double coreDropPa{3500.0};            // Pa central pressure deficit at intensity = 1
    double intensity{0.5};                // 0..1 current lifecycle strength at `centerTime`
    double intensityTarget{0.5};          // 0..1 committed relaxation target for C0 continuous sub-step decay (DREV-017)
    double intensityRate{};               // 1/s committed relaxation rate (0 = hold constant for manual test cells)
    double age{};                         // s elapsed since genesis
    double lifetime{432000.0};            // s characteristic lifecycle (~5 days)
    double spinPhase{};                   // rad accumulated spiral arm rotation
    double frontAngle{};                  // rad orientation offset for comma cold front / supercell anvil shear
    int arms{2};                          // 2 or 3 spiral rainbands for hurricanes
    uint64_t seed{};
};

// Combined local perturbation from all active storms at a point on S².
struct StormContribution {
    double dEast{};       // m/s additive zonal wind
    double dNorth{};      // m/s additive meridional wind
    double dPressurePa{}; // Pa additive pressure anomaly (negative in lows)
    double cloudTarget{}; // 0..1 storm-driven cloud cover target
    double cloudWeight{}; // 0..1 blend weight onto background cloudCover
    double precipMmH{};   // mm/h additive storm rainfall rate
    double vorticity{};   // 1/s additive cyclonic vorticity (signed for hemisphere)
};

} // namespace derivean::weather
