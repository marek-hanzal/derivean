#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns::detail {

bool isValidColumnStratigraphyAtIndex(const PlanetColumns& columns, std::size_t columnIndex) noexcept {
    const auto& stratigraphy = columns.stratigraphy;
    const std::uint32_t activeCount = static_cast<std::uint32_t>(stratigraphy.activeUnitCount[columnIndex]);
    if (activeCount > stratigraphy.layers.size() ||
        activeCount > columnStratigraphy::maximumStratigraphicUnitsPerColumn) {
        return false;
    }

    constexpr double carbonateCap =
        columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::carbonateAqueousSoluteIndex]
            .maximumPhysicalSolutionMassFraction;
    constexpr double silicaCap =
        columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::silicaAndIronAqueousSoluteIndex]
            .maximumPhysicalSolutionMassFraction;
    constexpr double haliteCap =
        columnStratigraphy::aqueousPoreSoluteTable[columnStratigraphy::haliteSaltsAqueousSoluteIndex]
            .maximumPhysicalSolutionMassFraction;
    constexpr double soluteFractionTolerance = 1.0e-5;

    double sumMafic = 0.0;
    double sumFelsic = 0.0;
    double sumCoarse = 0.0;
    double sumFine = 0.0;
    double sumCarbonate = 0.0;
    double sumEvaporite = 0.0;
    double sumIron = 0.0;
    double sumPoreFluid = 0.0;

    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
        const auto& layer = stratigraphy.layers[unitIndex];
        const double mafic = layer.maficSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double felsic = layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double coarse = layer.coarseClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double fine = layer.fineClasticMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double carbonate = layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double evaporite = layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double iron = layer.surfaceIronMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double poreFluid = layer.poreFluidMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double carbonateSolute = layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double silicaSolute = layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const double haliteSolute = layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
        const bool hasFloatSoluteFractions = columnIndex < layer.dissolvedCarbonateSoluteFraction.size() &&
                                             columnIndex < layer.dissolvedSilicaAndIronSoluteFraction.size() &&
                                             columnIndex < layer.dissolvedHaliteSaltsSoluteFraction.size();
        const float carbonateFraction =
            hasFloatSoluteFractions ? layer.dissolvedCarbonateSoluteFraction[columnIndex] : 0.0F;
        const float silicaFraction =
            hasFloatSoluteFractions ? layer.dissolvedSilicaAndIronSoluteFraction[columnIndex] : 0.0F;
        const float haliteFraction =
            hasFloatSoluteFractions ? layer.dissolvedHaliteSaltsSoluteFraction[columnIndex] : 0.0F;
        const float porosity = layer.porosityFraction[columnIndex];
        const float cementation = layer.cementationFraction[columnIndex];

        if (!std::isfinite(mafic) || mafic < 0.0 || !std::isfinite(felsic) || felsic < 0.0 || !std::isfinite(coarse) ||
            coarse < 0.0 || !std::isfinite(fine) || fine < 0.0 || !std::isfinite(carbonate) || carbonate < 0.0 ||
            !std::isfinite(evaporite) || evaporite < 0.0 || !std::isfinite(iron) || iron < 0.0 ||
            !std::isfinite(poreFluid) || poreFluid < 0.0 || !std::isfinite(carbonateSolute) || carbonateSolute < 0.0 ||
            !std::isfinite(silicaSolute) || silicaSolute < 0.0 || !std::isfinite(haliteSolute) || haliteSolute < 0.0 ||
            !std::isfinite(carbonateFraction) || carbonateFraction < 0.0F || !std::isfinite(silicaFraction) ||
            silicaFraction < 0.0F || !std::isfinite(haliteFraction) || haliteFraction < 0.0F ||
            !std::isfinite(porosity) || porosity < 0.0F ||
            porosity > columnStratigraphy::maximumStratigraphicPorosityFraction + 1.0e-5F ||
            !std::isfinite(cementation) || cementation < 0.0F || cementation > 1.0F ||
            (coarse + fine) > (mafic + felsic) + 1.0e-9 * std::max(mafic + felsic, 1.0)) {
            return false;
        }

        const double totalSoluteMass = carbonateSolute + silicaSolute + haliteSolute;
        if (!(poreFluid > 0.0)) {
            if (totalSoluteMass > 0.0 || carbonateFraction > 0.0F || silicaFraction > 0.0F || haliteFraction > 0.0F) {
                return false;
            }
        } else {
            const double totalSolution = poreFluid + totalSoluteMass;
            const double exactCarbonateFraction = carbonateSolute / totalSolution;
            const double exactSilicaFraction = silicaSolute / totalSolution;
            const double exactHaliteFraction = haliteSolute / totalSolution;
            const double exactTotalSoluteFraction = totalSoluteMass / totalSolution;
            const double floatTotalSoluteFraction = static_cast<double>(carbonateFraction) +
                                                    static_cast<double>(silicaFraction) +
                                                    static_cast<double>(haliteFraction);
            if (exactCarbonateFraction > carbonateCap + soluteFractionTolerance ||
                exactSilicaFraction > silicaCap + soluteFractionTolerance ||
                exactHaliteFraction > haliteCap + soluteFractionTolerance || exactTotalSoluteFraction >= 1.0 ||
                exactTotalSoluteFraction >
                    columnStratigraphy::maximumTotalPoreSoluteSolutionMassFraction + soluteFractionTolerance ||
                static_cast<double>(carbonateFraction) > carbonateCap + soluteFractionTolerance ||
                static_cast<double>(silicaFraction) > silicaCap + soluteFractionTolerance ||
                static_cast<double>(haliteFraction) > haliteCap + soluteFractionTolerance ||
                floatTotalSoluteFraction >= 1.0 ||
                floatTotalSoluteFraction >
                    columnStratigraphy::maximumTotalPoreSoluteSolutionMassFraction + soluteFractionTolerance) {
                return false;
            }
        }

        sumMafic += mafic;
        sumFelsic += felsic;
        sumCoarse += coarse;
        sumFine += fine;
        sumCarbonate += carbonate;
        sumEvaporite += evaporite;
        sumIron += iron;
        sumPoreFluid += poreFluid;
    }

    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[columnIndex], 1.0);
    const auto matchesDerived = [cellArea](double arealSum, double derivedMass) noexcept {
        const double expected = arealSum * cellArea;
        return std::abs(expected - derivedMass) <= 1.0e-9 * std::max({expected, derivedMass, 1.0});
    };
    // Validate unclamped stratigraphic evaporite thickness parity so stacked/advected salt horizons are never hidden.
    const double expectedEvaporiteThickness =
        sumEvaporite / columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    const double actualEvaporiteThickness = columns.evaporiteThicknessMeters[columnIndex];
    const bool evaporiteMatches = std::abs(expectedEvaporiteThickness - actualEvaporiteThickness) <=
                                  1.0e-9 * std::max({expectedEvaporiteThickness, actualEvaporiteThickness, 1.0});
    return matchesDerived(sumMafic, columns.basaltMassKilograms[columnIndex]) &&
           matchesDerived(sumFelsic, columns.felsicMassKilograms[columnIndex]) &&
           matchesDerived(sumCoarse, columns.coarseSiliciclasticMassKilograms[columnIndex]) &&
           matchesDerived(sumFine, columns.fineSiliciclasticMassKilograms[columnIndex]) &&
           matchesDerived(sumCarbonate, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) &&
           evaporiteMatches && matchesDerived(sumIron, columns.surfaceIronMassKilograms[columnIndex]) &&
           matchesDerived(sumPoreFluid, columns.crustalPoreFluidMassKilograms[columnIndex]);
}

} // namespace derivean::simulation::planetColumns::detail
