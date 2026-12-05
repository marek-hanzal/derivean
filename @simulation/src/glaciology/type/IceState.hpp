#pragma once

#include "geometry/type/Vec3.hpp"
#include "grid/type/GridTags.hpp"

#include <cstdint>
#include <vector>

namespace derivean::glaciology {

// Spatially resolved continental ice-sheet thickness, viscoelastic GIA load memory,
// and glacial occupancy/flux/direction history on TectonicGrid (docs/credits/ice.md).
struct IceState {
    std::vector<float> thicknessM;        // m of glacier ice at rho_ice = 917 kg/m^3 (Cuffey & Paterson 2010)
    std::vector<float> giaEffectiveLoadM; // m viscoelastic-lagged equivalent ice load for GIA flexure (Peltier 1974; Lambeck 1993)
    std::vector<float> occupancyYears;    // yr cumulative duration cell hosted grounded ice sheet (h_ice > 10 m)
    std::vector<float> fluxIntegralM2;    // m^2 cumulative integrated unit ice flux / sliding work for glacial morphology memory
    std::vector<geometry::Vec3> flowFluxVecM2; // m^2 cumulative flux-weighted tangent ice-flow vector on S^2 (survives melt)
    std::vector<double> ablationMeltM3Yr; // m^3/yr per-cell terrestrial ablation & basal meltwater runoff routed to local rivers
    std::vector<float> basalSlideSpeedMYr; // m/yr accepted basal sliding speed from last glaciology step (empty if unset)
    std::vector<float> basalMeltMYr;       // m/yr accepted basal melt rate (q_geo + q_def + q_slide) debited from ice
    bool lastSolveConverged{true};        // true iff the most recent implicit SIA solve converged cleanly

    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> thicknessSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{thicknessM};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const float> giaLoadSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const float>{giaEffectiveLoadM};
    }
    bool operator==(const IceState&) const = default;
};

} // namespace derivean::glaciology
