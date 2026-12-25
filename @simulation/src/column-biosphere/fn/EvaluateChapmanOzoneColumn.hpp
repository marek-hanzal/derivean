#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnBiosphere {

// Photochemical stratospheric ozone column [Dobson Units] as a function of surface O2 partial pressure (Kasting &
// Donahue 1980 JGR 85, 3255-3263; Segura et al. 2003 Astrobiology 3, 689-708; docs/credits.md). Anchors: 0 DU at 0 Pa,
// ~114 DU at 1e-3 PAL, ~183 DU at 1e-2 PAL, and 300 DU at 1 PAL (21,223 Pa).
[[nodiscard]] inline double evaluateChapmanOzoneColumnDobsonUnits(double oxygenPartialPressurePascals) noexcept {
    if (!std::isfinite(oxygenPartialPressurePascals) || !(oxygenPartialPressurePascals > 0.0)) {
        return 0.0;
    }
    const double presentAtmosphericLevelRatio =
        std::max(0.0, oxygenPartialPressurePascals / atmosphereState::earthReferenceOxygenPartialPressurePascals);
    const double powerTerm = std::pow(presentAtmosphericLevelRatio, 0.35);
    return (300.0 * powerTerm) / (0.16 + 0.84 * powerTerm);
}

} // namespace derivean::simulation::columnBiosphere
