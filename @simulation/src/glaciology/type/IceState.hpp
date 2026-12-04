#pragma once

#include <cstdint>
#include <vector>

namespace derivean::glaciology {

// Spatially resolved continental ice-sheet thickness, viscoelastic GIA load memory,
// and glacial occupancy/flux history on the spherical Voronoi grid (docs/credits/ice.md).
// Intentionally carries zero domain dependencies so isostasy, hydrology, and planet
// can read IceState or its spans without introducing domain cycles.
struct IceState {
    std::vector<float> thicknessM;        // m of glacier ice at rho_ice = 917 kg/m^3 (Cuffey & Paterson 2010)
    std::vector<float> giaEffectiveLoadM; // m viscoelastic-lagged equivalent ice load for GIA flexure (Peltier 1974; Lambeck 1993)
    std::vector<float> occupancyYears;    // yr cumulative duration cell hosted grounded ice sheet (h_ice > 10 m)
    std::vector<float> fluxIntegralM2;    // m^2 cumulative integrated unit ice flux / sliding work for glacial morphology memory
};

} // namespace derivean::glaciology
