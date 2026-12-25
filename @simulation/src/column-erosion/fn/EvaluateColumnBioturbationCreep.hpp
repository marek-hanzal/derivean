#pragma once

#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/schema/ColumnErosionWorkspace.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnErosion {

struct BioturbationCreepStepResult {
    double transportedSoilMassKilograms = 0.0;
    std::uint32_t activeEdgeCount = 0U;
};

// Aerobic burrowing and soil-mixing fauna oxygen gate Phi_O2_fauna = smoothstep(500, 4000 Pa, P_O2) in [0, 1].
[[nodiscard]] inline double evaluateBioturbationFaunaOxygenFactor(double oxygenPartialPressurePascals) noexcept {
    if (!std::isfinite(oxygenPartialPressurePascals) ||
        !(oxygenPartialPressurePascals > bioturbationFaunaOxygenLowerPascals)) {
        return 0.0;
    }
    return math::evaluateSmoothStep(bioturbationFaunaOxygenLowerPascals, bioturbationFaunaOxygenUpperPascals,
                                    oxygenPartialPressurePascals);
}

// Gabet, Reichman & Seabloom (2003) effective bioturbation soil diffusivity D_biotic [m^2/s]:
//   D_biotic = D_0 * (0.15 + 0.85 * Phi_O2_fauna) * f_vegetation(B) * min(1, h_soil / h_mobile).
// Strictly zero when vegetation biomass or soil thickness is zero.
[[nodiscard]] inline double evaluateBioturbationEffectiveDiffusivitySquareMetersPerSecond(
    double biomassCarbonDensityKilogramsPerSquareMeter, double soilThicknessMeters,
    double oxygenPartialPressurePascals) noexcept {
    if (!std::isfinite(biomassCarbonDensityKilogramsPerSquareMeter) ||
        !(biomassCarbonDensityKilogramsPerSquareMeter > 0.0) || !std::isfinite(soilThicknessMeters) ||
        !(soilThicknessMeters > 0.0)) {
        return 0.0;
    }
    const double vegetationActivity =
        columnBiosphere::evaluateColumnVegetationTraits(biomassCarbonDensityKilogramsPerSquareMeter)
            .rootCohesionFraction;
    const double faunaOxygenGate = evaluateBioturbationFaunaOxygenFactor(oxygenPartialPressurePascals);
    const double faunaMultiplier =
        bioturbationAnoxicCreepBaselineFraction + (1.0 - bioturbationAnoxicCreepBaselineFraction) * faunaOxygenGate;
    const double mobileRegolithFactor =
        std::clamp(soilThicknessMeters / bioturbationMobileRegolithDepthMeters, 0.0, 1.0);
    return bioturbationReferenceSoilDiffusivitySquareMetersPerSecond * faunaMultiplier * vegetationActivity *
           mobileRegolithFactor;
}

// Roering, Kirchner & Dietrich (1999) nonlinear hillslope soil flux per unit contour width [m^2/s]:
//   q_soil = D_biotic * slopeGradient / (1 - min((|slopeGradient| / S_critical)^2, 0.90))
// with smooth denominator floor >= 0.10 preventing singularity for slopes exceeding S_critical = 1.2.
[[nodiscard]] inline double evaluateBioturbationNonlinearSlopeFluxSquareMetersPerSecond(
    double effectiveDiffusivitySquareMetersPerSecond, double slopeGradient) noexcept {
    if (!std::isfinite(effectiveDiffusivitySquareMetersPerSecond) ||
        !(effectiveDiffusivitySquareMetersPerSecond > 0.0) || !std::isfinite(slopeGradient) || slopeGradient == 0.0) {
        return 0.0;
    }
    const double clampedSlopeRatio = std::min(std::abs(slopeGradient) / bioturbationCriticalHillslopeGradient, 1.0);
    const double denominator =
        1.0 - std::min(clampedSlopeRatio * clampedSlopeRatio, bioturbationMaximumSlopeRatioSquared);
    return (effectiveDiffusivitySquareMetersPerSecond * slopeGradient) / denominator;
}

// Conservative zero-scatter dry-to-dry Voronoi edge bioturbation soil-creep pass preserving exact silicate mass, soil
// mass, crustal internal energy, coarse + fine + soil <= basalt + felsic, and 1T == NT bitwise parity.
[[nodiscard]] BioturbationCreepStepResult evaluateColumnBioturbationCreep(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double durationSeconds, std::size_t cellChunkSize, std::size_t edgeChunkSize, ColumnErosionWorkspace& workspace,
    core::WorkQueue* workQueue, const columnHydrosphere::HydrosphereErosionClimateContext* climateContext = nullptr);

namespace detail {

[[nodiscard]] inline double computeEffectiveBioturbationCryosphereCover(
    const planetColumns::PlanetColumns& columns,
    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext, std::uint32_t cellIndex) noexcept {
    double cryosphereCover =
        (cellIndex < columns.surfaceIceFraction.size() && std::isfinite(columns.surfaceIceFraction[cellIndex]))
            ? std::clamp(columns.surfaceIceFraction[cellIndex], 0.0, 1.0)
            : 0.0;
    if (climateContext != nullptr && climateContext->valid) {
        const double snowCover =
            (cellIndex < climateContext->equilibriumSnowIceFraction.size() &&
             std::isfinite(climateContext->equilibriumSnowIceFraction[cellIndex]))
                ? std::clamp(static_cast<double>(climateContext->equilibriumSnowIceFraction[cellIndex]), 0.0, 1.0)
                : 0.0;
        const double glacierCover =
            (cellIndex < climateContext->equilibriumGlacierFraction.size() &&
             std::isfinite(climateContext->equilibriumGlacierFraction[cellIndex]))
                ? std::clamp(static_cast<double>(climateContext->equilibriumGlacierFraction[cellIndex]), 0.0, 1.0)
                : 0.0;
        cryosphereCover = std::max(cryosphereCover, std::max(snowCover, glacierCover));
    }
    return cryosphereCover;
}

[[nodiscard]] inline EdgeErosionTransfer buildBioturbationEdgeTransfer(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactEdgeMetrics& metrics, double rawSignedMass,
    const ColumnErosionWorkspace& workspace) noexcept {
    if (rawSignedMass == 0.0) {
        return {};
    }
    const bool firstIsDonor = rawSignedMass > 0.0;
    const std::uint32_t donorCell = firstIsDonor ? metrics.firstCellIndex : metrics.secondCellIndex;
    const double donorLimiter = workspace.cellDonorLimiter[donorCell];
    const double donorSilicate = columns.basaltMassKilograms[donorCell] + columns.felsicMassKilograms[donorCell];
    if (!(donorLimiter > 0.0) || !(donorSilicate > 0.0)) {
        return {};
    }
    const double limitedFraction = std::clamp((std::abs(rawSignedMass) * donorLimiter) / donorSilicate, 0.0, 1.0);
    const double movedBasalt = columns.basaltMassKilograms[donorCell] * limitedFraction;
    const double movedFelsic = columns.felsicMassKilograms[donorCell] * limitedFraction;
    const double movedSoil = movedBasalt + movedFelsic;
    const double movedEnergy = movedSoil * workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[donorCell];
    return EdgeErosionTransfer{
        .directionSign = firstIsDonor ? 1.0 : -1.0,
        .basaltMassKilograms = movedBasalt,
        .felsicMassKilograms = movedFelsic,
        .crustInternalEnergyJoules = movedEnergy,
        .donorRemovedSoilKilograms = movedSoil,
        .receiverAddedSoilKilograms = movedSoil,
    };
}

} // namespace detail

} // namespace derivean::simulation::columnErosion
