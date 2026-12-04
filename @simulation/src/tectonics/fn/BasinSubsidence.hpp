#pragma once

#include "astronomy/constant/Sky.hpp"
#include "tectonics/type/TectonicsContext.hpp"

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

// Active strike-slip shear threshold (0.5 * 1e-15 s^-1 in yr^-1) for transtensional
// releasing-bend pull-apart basins (Mann et al. 1983; Wakabayashi et al. 2004;
// Kohlstedt et al. 1995, credits/planet.md).
inline constexpr double TranstensionShearThreshold = 0.5e-15 * astronomy::JulianYear;

// Minimum cratonic keel share and continental felsic thickness for intracratonic sag
// basins driven by mafic underplate densification & thermal relaxation
// (Baird et al. 1995; Kaminski & Jaupart 2000; Sleep 2009, credits/planet.md).
inline constexpr double IntracratonicSagMinKeel = 0.25;
inline constexpr double IntracratonicSagMinFelsicM = 25'000.0;

// Pure kinematic indicator in [0, 1] of active strike-slip releasing-bend transtension:
// strictly positive iff shearRate > TranstensionShearThreshold && divergence > 0
// && shearRate > divergence (Mann et al. 1983; Wakabayashi et al. 2004).
// Exposed so structural boundary classification (#43) can tag BoundaryClass::PullApart.
double transtensionIntensity(double shearRate, double divergence);

// Advance localized transtensional pull-apart thinning/stretching and intracratonic
// mafic-underplate garnet-granulite/eclogite sag subsidence conservatively.
void stepBasinSubsidence(const CrustExchangeInput& in, double dtYears, double seconds,
                         double radScale, core::Workers* workers = nullptr);

} // namespace derivean::tectonics
