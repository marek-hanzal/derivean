#pragma once

#include "column-tectonics/constant/ColumnTectonicsMagmatismConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Pressure- and composition-controlled buoyant felsic/intermediate crustal addition efficiency of hydrous subduction-
// zone arc magmatism (Jagoutz & Schmidt 2013; Kelemen & Behn 2016; Alonso-Perez, Muntener & Ulmer 2009; Chiaradia 2015;
// Farner & Lee 2017; Annen, Blundy & Sparks 2006; Hildreth & Moorbath 1988): returns
// lowPressureBuoyantArcDifferentiateFraction (0.33) for both shallow intra-oceanic arcs (P_Moho <= 0.40 GPa) and thick
// pure-mafic oceanic plateaus/arcs lacking fertile felsic lower crust (e.g. Kohistan 30-40 km mafic arc or 25 km
// Archean basaltic crust), transitioning smoothly across [0.40, 0.80] GPa Moho pressure and [0.02, 0.15] pre-existing
// felsic mass fraction to 1.00 on mature continental-margin Deep Crustal Hot Zones (MASH).
[[nodiscard]] inline double computeOverridingCrustArcDifferentiationEfficiency(
    double mohoOverburdenPressurePascals, double preExistingFelsicMassFraction) noexcept {
    const double pressureFactor =
        math::evaluateSmoothStep(mohoArcDifferentiationOnsetPressurePascals, mohoArcDifferentiationFullPressurePascals,
                                 std::max(0.0, mohoOverburdenPressurePascals));
    const double fertileCrustFactor = math::evaluateSmoothStep(overridingCrustFertileFelsicOnsetMassFraction,
                                                               overridingCrustFertileFelsicFullMassFraction,
                                                               std::clamp(preExistingFelsicMassFraction, 0.0, 1.0));
    return lowPressureBuoyantArcDifferentiateFraction +
           (1.0 - lowPressureBuoyantArcDifferentiateFraction) * pressureFactor * fertileCrustFactor;
}

[[nodiscard]] inline double computeColumnOverridingCrustArcDifferentiationEfficiency(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex) noexcept {
    const double gravityMetersPerSecondSquared = std::max(0.0, columns.parameters.surfaceGravityMetersPerSecondSquared);
    const double stratifiedCrustMassPerArea =
        columnIndex < columns.crustalTotalMassPerAreaKilogramsPerSquareMeter.size()
            ? std::max(0.0, columns.crustalTotalMassPerAreaKilogramsPerSquareMeter[columnIndex])
            : 0.0;
    const double basaltMassPerArea = std::max(0.0, columns.basaltThicknessMeters[columnIndex]) *
                                     planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    const double felsicMassPerArea = std::max(0.0, columns.felsicThicknessMeters[columnIndex]) *
                                     planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    const double totalCrustMassPerArea = std::max(stratifiedCrustMassPerArea, basaltMassPerArea + felsicMassPerArea);
    const double mohoOverburdenPressurePascals = totalCrustMassPerArea * gravityMetersPerSecondSquared;
    const double preExistingFelsicMassFraction =
        totalCrustMassPerArea > 0.0 ? std::clamp(felsicMassPerArea / totalCrustMassPerArea, 0.0, 1.0) : 0.0;
    return computeOverridingCrustArcDifferentiationEfficiency(mohoOverburdenPressurePascals,
                                                              preExistingFelsicMassFraction);
}

} // namespace derivean::simulation::columnTectonics
