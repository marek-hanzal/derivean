#pragma once

#include "crustal-surface/schema/ColumnRecycledCrustMass.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"

#include <expected>
#include <span>
#include <string>

namespace derivean::simulation::crustalTectonics {

struct CrustalSurfaceMantleFeedbackSummary {
    double recycledRootMassRequestedKilograms = 0.0;
    double recycledRootMassReturnedKilograms = 0.0;
    double recycledRootMassResidualKilograms = 0.0;
    double recycledRootMassMaterializedKilograms = 0.0;
    double subductionRecycledMassRequestedKilograms = 0.0;
    double subductionRecycledMassReturnedKilograms = 0.0;
    double subductionRecycledMassResidualKilograms = 0.0;
    double subductionRecycledMassMaterializedKilograms = 0.0;
    double ridgeBasaltConvertedMassKilograms = 0.0;
    double appliedColdSlabCoolingEnergyJoules = 0.0;
    double externalImpactorMassKilograms = 0.0;
    double externalImpactorMetallicMassKilograms = 0.0;
    double externalImpactorSilicateMassKilograms = 0.0;
    double externalImpactorVolatileMassKilograms = 0.0;
    double externalImpactorHydrousMassKilograms = 0.0;
    double externalImpactThermalEnergyJoules = 0.0;
    bool fieldsModified = false;
};

// Conservatively couples 2D crustal-surface evolution back into the 3D mantle reservoir:
// 1. Returns delaminated and thermally ablated crustal roots from the outermost shell (K-1) into the upper mantle
//    (K-2) via equal-mass counter-exchange (exact per-species mass and total internal energy conservation).
// 2. Returns ordinary subducted oceanic crust past the volcanic arc from K-1 into K-2 via the same conservative
//    equal-mass counter-exchange, tracked separately from delamination/ablation.
// 3. Converts peridotite basement to decompression basalt inside K-1 for active spreading-ridge accretion within the
//    same conserved chemical family (exact family mass and internal energy conservation).
// 4. Exchanges any remaining non-double-counted cold-slab lithospheric thermal deficit strictly locally between
//    upper mantle (K-2) and surface shell (K-1) within the same trench column (exact per-column energy conservation,
//    bounded by passive overturn equilibrium u_{K-2}' >= u_{K-1}', with zero non-local trench->ridge teleportation).
// 5. Conservatively injects external accreted bolide species mass (with outer-shell reference volume expansion) and
//    shock thermal energy into outer shell (K-1), recording exact external totals on summary (CEB-26).
[[nodiscard]] std::expected<CrustalSurfaceMantleFeedbackSummary, std::string> applyCrustalSurfaceMantleFeedback(
    world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws,
    std::span<const double> columnHorizontalDivergencesPerSecond,
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnRecycledRootMasses,
    std::span<const double> columnRidgeAccretedBasaltMassKilograms,
    std::span<const double> columnColdSlabThermalDeficitJoules,
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnSubductionRecycledMasses = {},
    std::span<const crustalSurface::ColumnRecycledCrustMass> columnImpactorAccretedMasses = {},
    std::span<const double> columnImpactShockThermalEnergyJoules = {});

} // namespace derivean::simulation::crustalTectonics
