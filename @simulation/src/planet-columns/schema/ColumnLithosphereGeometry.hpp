#pragma once

namespace derivean::simulation::planetColumns {

// Authoritative unified thermal-mechanical lithospheric column geometry (Jordan 1978; Jaupart & Mareschal 2003;
// Burov & Diament 1995; docs/credits.md):
//  - lithosphereThicknessMeters (H_L) is the single total thermal and mechanical lithospheric lid thickness from the
//    surface to the lithosphere-asthenosphere boundary, bounded to [0, maximumLithosphereThicknessMeters]. No module
//    stacks H_L + H_keel.
//  - cratonicKeelThicknessMeters (H_keel) is the chemically depleted sub-Moho lithospheric mantle root lying strictly
//    inside [H_crust, H_L], so effectiveSubMohoKeelThicknessMeters = clamp(H_keel, 0, max(0, H_L - H_crust)).
struct ColumnLithosphereGeometry {
    double totalCrustThicknessMeters = 0.0;
    double thermalLithosphereThicknessMeters = 0.0;
    double subMohoMantleLidThicknessMeters = 0.0;
    double effectiveSubMohoKeelThicknessMeters = 0.0;
};

} // namespace derivean::simulation::planetColumns
