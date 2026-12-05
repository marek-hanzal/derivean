#pragma once

#include "astronomy/constant/Sky.hpp"
#include "tectonics/type/TectonicsContext.hpp"

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

// Active strike-slip shear threshold (0.5 * 1e-15 s^-1 in yr^-1) and host-crust
// qualification thresholds for transtensional releasing-bend pull-apart basins
// (Mann et al. 1983; Wakabayashi et al. 2004; Kohlstedt et al. 1995, credits/planet.md).
inline constexpr double TranstensionShearThreshold = 0.5e-15 * astronomy::JulianYear;
inline constexpr double ContinentalPullApartFelsicM = 8'000.0;
inline constexpr double OceanicTransformDamageMin = 0.25;

// Minimum cratonic keel share and continental felsic thickness for intracratonic sag
// basins driven by mafic underplate densification & thermal relaxation
// (Baird et al. 1995; Kaminski & Jaupart 2000; Sleep 2009, credits/planet.md).
inline constexpr double IntracratonicSagMinKeel = 0.25;
inline constexpr double IntracratonicSagMinFelsicM = 25'000.0;

// Pure kinematic indicator in [0, 1] of active strike-slip releasing-bend transtension:
// strictly positive iff shearRate > TranstensionShearThreshold && divergence > 0
// && shearRate > divergence (Mann et al. 1983; Wakabayashi et al. 2004).
double transtensionIntensity(double shearRate, double divergence);

// Shared pull-apart host qualification gate (continental strike-slip belt >= 8 km felsic
// or mature fault-damaged transform damage > 0.25 on positive solid lid) used identically
// by stepBasinSubsidence and StructuralFabric BoundaryClass::PullApart tagging.
inline bool qualifiesForPullApartBasin(double solidLidM, double felsicThicknessM, double damage) noexcept {
    return (solidLidM > 0.0)
        && (felsicThicknessM >= ContinentalPullApartFelsicM || damage > OceanicTransformDamageMin);
}

// Qualifying pull-apart basin intensity in [0, 1]: nonzero iff both host qualification
// and releasing-bend transtension kinematics hold.
inline double pullApartBasinIntensity(double solidLidM, double felsicThicknessM, double damage,
                                      double shearRate, double divergence) {
    if (!qualifiesForPullApartBasin(solidLidM, felsicThicknessM, damage)) return 0.0;
    return transtensionIntensity(shearRate, divergence);
}

// Advance localized transtensional pull-apart thinning/stretching and intracratonic
// mafic-underplate garnet-granulite/eclogite sag subsidence conservatively.
void stepBasinSubsidence(const CrustExchangeInput& in, double dtYears, double seconds,
                         double radScale, core::Workers* workers = nullptr);

} // namespace derivean::tectonics
