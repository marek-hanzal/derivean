#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/schema/HorizonDominantLithology.hpp"
#include "column-stratigraphy/schema/StratigraphicHorizonUnit.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnStratigraphy {

// Nonnegative clamped solid and pore-fluid areal mass breakdown for one stratigraphic horizon unit [kg/m^2].
struct StratigraphicHorizonConstituentBreakdown {
    double maficMassPerArea = 0.0;
    double felsicMassPerArea = 0.0;
    double silicateMassPerArea = 0.0;
    double coarseClasticMassPerArea = 0.0;
    double fineClasticMassPerArea = 0.0;
    double crystallineMaficMassPerArea = 0.0;
    double crystallineFelsicMassPerArea = 0.0;
    double carbonateRockMassPerArea = 0.0;
    double evaporiteMassPerArea = 0.0;
    double surfaceIronMassPerArea = 0.0;
    double poreFluidMassPerArea = 0.0;
    double dissolvedSoluteMassPerArea = 0.0;
    double totalSolidMassPerArea = 0.0;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
};

// Exact Athy (1930) / Sclater & Christie (1980, JGR 85:3711-3739) self-compacted mean depositional porosity for a
// freshly emplaced layer of solid grain thickness solidThicknessMeters: integrates dz_solid / dz_bulk = 1 - phi_0 *
// exp(-c * z_bulk) analytically via 4 strictly-convex Newton iterations so thin veneers keep surface porosity while
// thick deep-time deposits compact under their own overburden weight upon emplacement.
[[nodiscard]] inline float computeSelfCompactedDepositionalPorosityFraction(double surfacePorosityFraction,
                                                                            double compactionDecayPerMeter,
                                                                            double solidThicknessMeters) noexcept {
    const double clampedSurfacePorosity =
        std::clamp(surfacePorosityFraction, 0.0, static_cast<double>(maximumStratigraphicPorosityFraction));
    if (!(clampedSurfacePorosity > 0.0) || !(compactionDecayPerMeter > 0.0) || !(solidThicknessMeters > 0.0)) {
        return static_cast<float>(clampedSurfacePorosity);
    }
    double bulkThickness = solidThicknessMeters / std::max(1.0 - clampedSurfacePorosity, 0.05);
    const double inverseDecay = 1.0 / compactionDecayPerMeter;
    for (int iteration = 0; iteration < 4; ++iteration) {
        const double exponent = std::min(compactionDecayPerMeter * bulkThickness, 60.0);
        const double exponentialDecayFactor = std::exp(-exponent);
        const double residual = bulkThickness - clampedSurfacePorosity * inverseDecay * (1.0 - exponentialDecayFactor) -
                                solidThicknessMeters;
        const double derivative = std::max(1.0 - clampedSurfacePorosity * exponentialDecayFactor, 0.05);
        bulkThickness = std::max(solidThicknessMeters, bulkThickness - residual / derivative);
    }
    const double meanPorosity =
        bulkThickness > 0.0 ? (1.0 - solidThicknessMeters / bulkThickness) : clampedSurfacePorosity;
    return static_cast<float>(std::clamp(meanPorosity, 0.0, clampedSurfacePorosity));
}

// Synchronizes the derived float32 IUPAC solution mass fractions w_k = m_k / (m_water + sum_j m_j) from authoritative
// double-precision areal solute masses [kg/m^2], guaranteeing 0 <= w_k < 1 and sum_k w_k < 1 whenever m_water > 0.
inline void syncStratigraphicUnitSoluteFractionsFromMasses(StratigraphicHorizonUnit& unit) noexcept {
    const double fluid = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
    const double carbonate = std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
    const double silica = std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
    const double halite = std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
    const double totalSolution = fluid + carbonate + silica + halite;
    if (fluid > 0.0 && totalSolution > 0.0) {
        unit.dissolvedCarbonateSoluteFraction = static_cast<float>(carbonate / totalSolution);
        unit.dissolvedSilicaAndIronSoluteFraction = static_cast<float>(silica / totalSolution);
        unit.dissolvedHaliteSaltsSoluteFraction = static_cast<float>(halite / totalSolution);
    } else {
        unit.dissolvedCarbonateSoluteFraction = 0.0F;
        unit.dissolvedSilicaAndIronSoluteFraction = 0.0F;
        unit.dissolvedHaliteSaltsSoluteFraction = 0.0F;
    }
}

[[nodiscard]] inline double computeHorizonDissolvedSoluteMassPerAreaKilogramsPerSquareMeter(
    const StratigraphicHorizonUnit& unit) noexcept {
    return std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter) +
           std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);
}

// Enforces per-unit sub-partition bounds (coarse + fine <= mafic + felsic) and clamps normalized state fractions.
inline void clampStratigraphicHorizonUnitInPlace(StratigraphicHorizonUnit& unit) noexcept {
    unit.maficSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.maficSilicateMassPerAreaKilogramsPerSquareMeter);
    unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
    unit.coarseClasticMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.coarseClasticMassPerAreaKilogramsPerSquareMeter);
    unit.fineClasticMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.fineClasticMassPerAreaKilogramsPerSquareMeter);
    unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter);
    unit.evaporiteMassPerAreaKilogramsPerSquareMeter = std::max(0.0, unit.evaporiteMassPerAreaKilogramsPerSquareMeter);
    unit.surfaceIronMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.surfaceIronMassPerAreaKilogramsPerSquareMeter);
    unit.poreFluidMassPerAreaKilogramsPerSquareMeter = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
    unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
    unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter);
    unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter =
        std::max(0.0, unit.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter);

    const double totalSilicate =
        unit.maficSilicateMassPerAreaKilogramsPerSquareMeter + unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    const double totalClastic =
        unit.coarseClasticMassPerAreaKilogramsPerSquareMeter + unit.fineClasticMassPerAreaKilogramsPerSquareMeter;
    if (totalClastic > totalSilicate) {
        if (totalSilicate > 0.0) {
            const double scale = totalSilicate / totalClastic;
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter =
                std::min(totalSilicate, unit.coarseClasticMassPerAreaKilogramsPerSquareMeter * scale);
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter =
                std::max(0.0, std::min(unit.fineClasticMassPerAreaKilogramsPerSquareMeter * scale,
                                       totalSilicate - unit.coarseClasticMassPerAreaKilogramsPerSquareMeter));
        } else {
            unit.coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
            unit.fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
        }
    }

    const double soluteMassTotal = computeHorizonDissolvedSoluteMassPerAreaKilogramsPerSquareMeter(unit);
    if (soluteMassTotal > 0.0 || !(unit.poreFluidMassPerAreaKilogramsPerSquareMeter > 0.0)) {
        syncStratigraphicUnitSoluteFractionsFromMasses(unit);
    } else {
        unit.dissolvedCarbonateSoluteFraction = std::clamp(unit.dissolvedCarbonateSoluteFraction, 0.0F, 1.0F);
        unit.dissolvedSilicaAndIronSoluteFraction = std::clamp(unit.dissolvedSilicaAndIronSoluteFraction, 0.0F, 1.0F);
        unit.dissolvedHaliteSaltsSoluteFraction = std::clamp(unit.dissolvedHaliteSaltsSoluteFraction, 0.0F, 1.0F);
    }
    unit.porosityFraction = std::clamp(unit.porosityFraction, 0.0F, maximumStratigraphicPorosityFraction);
    unit.cementationFraction = std::clamp(unit.cementationFraction, 0.0F, 1.0F);
    unit.brittleDamageFraction = std::clamp(unit.brittleDamageFraction, 0.0F, 1.0F);
    unit.fabricCoherenceFraction = std::clamp(unit.fabricCoherenceFraction, 0.0F, 1.0F);
    unit.depositionLocalizationFraction = std::clamp(unit.depositionLocalizationFraction, 0.0F, 1.0F);
    unit.basalUnconformitySharpness = std::clamp(unit.basalUnconformitySharpness, 0.0F, 1.0F);
    unit.depositionTimeGigayears = std::max(0.0F, unit.depositionTimeGigayears);
}

[[nodiscard]] inline bool isPureCrystallineSilicateOrIronUnit(const StratigraphicHorizonUnit& unit) noexcept {
    return !(unit.coarseClasticMassPerAreaKilogramsPerSquareMeter > 0.0) &&
           !(unit.fineClasticMassPerAreaKilogramsPerSquareMeter > 0.0) &&
           !(unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter > 0.0) &&
           !(unit.evaporiteMassPerAreaKilogramsPerSquareMeter > 0.0);
}

[[nodiscard]] inline StratigraphicHorizonConstituentBreakdown decomposeStratigraphicHorizonConstituents(
    const StratigraphicHorizonUnit& unit) noexcept {
    StratigraphicHorizonConstituentBreakdown breakdown{};
    breakdown.maficMassPerArea = std::max(0.0, unit.maficSilicateMassPerAreaKilogramsPerSquareMeter);
    breakdown.felsicMassPerArea = std::max(0.0, unit.felsicSilicateMassPerAreaKilogramsPerSquareMeter);
    breakdown.silicateMassPerArea = breakdown.maficMassPerArea + breakdown.felsicMassPerArea;
    breakdown.coarseClasticMassPerArea =
        std::min(std::max(0.0, unit.coarseClasticMassPerAreaKilogramsPerSquareMeter), breakdown.silicateMassPerArea);
    breakdown.fineClasticMassPerArea =
        std::min(std::max(0.0, unit.fineClasticMassPerAreaKilogramsPerSquareMeter),
                 std::max(0.0, breakdown.silicateMassPerArea - breakdown.coarseClasticMassPerArea));
    const double crystallineSilicate = std::max(
        0.0, breakdown.silicateMassPerArea - (breakdown.coarseClasticMassPerArea + breakdown.fineClasticMassPerArea));
    const double crystallineShare =
        breakdown.silicateMassPerArea > 0.0 ? (crystallineSilicate / breakdown.silicateMassPerArea) : 0.0;
    breakdown.crystallineMaficMassPerArea = breakdown.maficMassPerArea * crystallineShare;
    breakdown.crystallineFelsicMassPerArea = breakdown.felsicMassPerArea * crystallineShare;
    breakdown.carbonateRockMassPerArea = std::max(0.0, unit.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter) *
                                         stoichiometricCarbonateMassPerCarbonDioxideMass;
    breakdown.evaporiteMassPerArea = std::max(0.0, unit.evaporiteMassPerAreaKilogramsPerSquareMeter);
    breakdown.surfaceIronMassPerArea = std::max(0.0, unit.surfaceIronMassPerAreaKilogramsPerSquareMeter);
    breakdown.poreFluidMassPerArea = std::max(0.0, unit.poreFluidMassPerAreaKilogramsPerSquareMeter);
    breakdown.dissolvedSoluteMassPerArea = computeHorizonDissolvedSoluteMassPerAreaKilogramsPerSquareMeter(unit);
    breakdown.totalSolidMassPerArea = breakdown.silicateMassPerArea + breakdown.carbonateRockMassPerArea +
                                      breakdown.evaporiteMassPerArea + breakdown.surfaceIronMassPerArea;

    double maximumMass = 0.0;
    const auto consider = [&](double candidateMass, HorizonDominantLithology candidateLithology) noexcept {
        if (candidateMass > maximumMass) {
            maximumMass = candidateMass;
            breakdown.dominantLithology = candidateLithology;
        }
    };
    consider(breakdown.crystallineMaficMassPerArea, HorizonDominantLithology::CrystallineMafic);
    consider(breakdown.crystallineFelsicMassPerArea, HorizonDominantLithology::CrystallineFelsic);
    consider(breakdown.coarseClasticMassPerArea, HorizonDominantLithology::CoarseClastic);
    consider(breakdown.fineClasticMassPerArea, HorizonDominantLithology::FineClastic);
    consider(breakdown.carbonateRockMassPerArea, HorizonDominantLithology::Carbonate);
    consider(breakdown.evaporiteMassPerArea, HorizonDominantLithology::Evaporite);
    consider(breakdown.surfaceIronMassPerArea, HorizonDominantLithology::MetallicIron);
    return breakdown;
}

[[nodiscard]] inline HorizonDominantLithology classifyHorizonDominantLithology(
    const StratigraphicHorizonUnit& unit) noexcept {
    return decomposeStratigraphicHorizonConstituents(unit).dominantLithology;
}

[[nodiscard]] inline bool isCrystallineDominatedUnit(const StratigraphicHorizonUnit& unit) noexcept {
    if (isPureCrystallineSilicateOrIronUnit(unit)) {
        return true;
    }
    const auto breakdown = decomposeStratigraphicHorizonConstituents(unit);
    if (!(breakdown.totalSolidMassPerArea > 0.0)) {
        return false;
    }
    const double sedimentMass = breakdown.coarseClasticMassPerArea + breakdown.fineClasticMassPerArea +
                                breakdown.carbonateRockMassPerArea + breakdown.evaporiteMassPerArea;
    return sedimentMass <= crystallineDominatedMaximumSedimentMassFraction * breakdown.totalSolidMassPerArea;
}

} // namespace derivean::simulation::columnStratigraphy
