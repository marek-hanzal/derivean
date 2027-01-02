#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyDerivedSummary.hpp"
#include "column-stratigraphy/schema/ColumnStratigraphyState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::columnStratigraphy::detail {

inline constexpr double surfaceExposureMaskThicknessMeters = 200.0;
inline constexpr double inverseMaficDensity = 1.0 / maficGrainDensityKilogramsPerCubicMeter;
inline constexpr double inverseFelsicDensity = 1.0 / felsicGrainDensityKilogramsPerCubicMeter;
inline constexpr double inverseCarbonateDensity = 1.0 / carbonateGrainDensityKilogramsPerCubicMeter;
inline constexpr double inverseEvaporiteDensity = 1.0 / evaporiteGrainDensityKilogramsPerCubicMeter;
inline constexpr double inverseIronDensity = 1.0 / surfaceIronGrainDensityKilogramsPerCubicMeter;
inline constexpr double inversePoreFluidDensity = 1.0 / poreFluidReferenceDensityKilogramsPerCubicMeter;

struct StratigraphicLayerReadPointers {
    const double* maficMassPerArea = nullptr;
    const double* felsicMassPerArea = nullptr;
    const double* coarseClasticMassPerArea = nullptr;
    const double* fineClasticMassPerArea = nullptr;
    const double* carbonateCarbonDioxideMassPerArea = nullptr;
    const double* evaporiteMassPerArea = nullptr;
    const double* surfaceIronMassPerArea = nullptr;
    const double* poreFluidMassPerArea = nullptr;
    const double* dissolvedCarbonateSoluteMassPerArea = nullptr;
    const double* dissolvedSilicaAndIronSoluteMassPerArea = nullptr;
    const double* dissolvedHaliteSaltsSoluteMassPerArea = nullptr;
    const float* porosityFraction = nullptr;
    const float* cementationFraction = nullptr;
    const float* brittleDamageFraction = nullptr;
};

template <typename LayerType, typename PointerBundleType>
inline void assignCoreStratigraphicLayerPointers(LayerType& layer, PointerBundleType& pointers) noexcept {
    pointers.maficMassPerArea = layer.maficSilicateMassPerAreaKilogramsPerSquareMeter.data();
    pointers.felsicMassPerArea = layer.felsicSilicateMassPerAreaKilogramsPerSquareMeter.data();
    pointers.coarseClasticMassPerArea = layer.coarseClasticMassPerAreaKilogramsPerSquareMeter.data();
    pointers.fineClasticMassPerArea = layer.fineClasticMassPerAreaKilogramsPerSquareMeter.data();
    pointers.carbonateCarbonDioxideMassPerArea = layer.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter.data();
    pointers.evaporiteMassPerArea = layer.evaporiteMassPerAreaKilogramsPerSquareMeter.data();
    pointers.surfaceIronMassPerArea = layer.surfaceIronMassPerAreaKilogramsPerSquareMeter.data();
    pointers.poreFluidMassPerArea = layer.poreFluidMassPerAreaKilogramsPerSquareMeter.data();
    pointers.dissolvedCarbonateSoluteMassPerArea =
        layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter.data();
    pointers.dissolvedSilicaAndIronSoluteMassPerArea =
        layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter.data();
    pointers.dissolvedHaliteSaltsSoluteMassPerArea =
        layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter.data();
    pointers.porosityFraction = layer.porosityFraction.data();
    pointers.cementationFraction = layer.cementationFraction.data();
    pointers.brittleDamageFraction = layer.brittleDamageFraction.data();
}

[[nodiscard]] inline StratigraphicLayerReadPointers buildLayerReadPointers(
    const StratigraphicHorizonLayer& layer) noexcept {
    StratigraphicLayerReadPointers pointers{};
    assignCoreStratigraphicLayerPointers(layer, pointers);
    return pointers;
}

[[nodiscard]] inline bool tryEvaluateSingleUnitPureCrystallineSummary(
    const StratigraphicLayerReadPointers& layer, std::size_t columnIndex,
    ColumnStratigraphyDerivedSummary& summary) noexcept {
    if (layer.porosityFraction[columnIndex] > 0.0F || layer.coarseClasticMassPerArea[columnIndex] > 0.0 ||
        layer.fineClasticMassPerArea[columnIndex] > 0.0 || layer.carbonateCarbonDioxideMassPerArea[columnIndex] > 0.0 ||
        layer.evaporiteMassPerArea[columnIndex] > 0.0 || layer.poreFluidMassPerArea[columnIndex] > 0.0 ||
        layer.dissolvedCarbonateSoluteMassPerArea[columnIndex] > 0.0 ||
        layer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex] > 0.0 ||
        layer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex] > 0.0) {
        return false;
    }
    const double mafic = std::max(0.0, layer.maficMassPerArea[columnIndex]);
    const double felsic = std::max(0.0, layer.felsicMassPerArea[columnIndex]);
    const double iron = std::max(0.0, layer.surfaceIronMassPerArea[columnIndex]);
    const double totalMass = mafic + felsic + iron;
    summary.maficMassPerAreaKilogramsPerSquareMeter = mafic;
    summary.felsicMassPerAreaKilogramsPerSquareMeter = felsic;
    summary.surfaceIronMassPerAreaKilogramsPerSquareMeter = iron;
    summary.maficSilicateReferenceThicknessMeters = mafic * inverseMaficDensity;
    summary.felsicReferenceThicknessMeters = felsic * inverseFelsicDensity;
    const double totalThickness = summary.maficSilicateReferenceThicknessMeters +
                                  summary.felsicReferenceThicknessMeters + iron * inverseIronDensity;
    summary.totalThicknessMeters = totalThickness;
    summary.totalMassPerAreaKilogramsPerSquareMeter = totalMass;
    summary.hydrostaticMomentKilogramsPerMeter = 0.5 * totalThickness * totalMass;
    const double conductivity = totalMass > 0.0 ? ((mafic * maficMatrixThermalConductivityWattsPerMeterKelvin +
                                                    felsic * felsicMatrixThermalConductivityWattsPerMeterKelvin +
                                                    iron * surfaceIronMatrixThermalConductivityWattsPerMeterKelvin) /
                                                   totalMass)
                                                : maficMatrixThermalConductivityWattsPerMeterKelvin;
    summary.thermalResistanceSquareMeterKelvinPerWatt = totalThickness / std::max(conductivity, 1.0e-3);
    summary.upperHalfThermalResistanceSquareMeterKelvinPerWatt =
        0.5 * summary.thermalResistanceSquareMeterKelvinPerWatt;
    summary.exposedThicknessMeters = static_cast<float>(totalThickness);
    if (totalThickness > 0.0 && totalMass > 0.0) {
        summary.exposedCrystallineMaficFraction = static_cast<float>(std::clamp(mafic / totalMass, 0.0, 1.0));
        summary.exposedCrystallineFelsicFraction = static_cast<float>(std::clamp(felsic / totalMass, 0.0, 1.0));
    }
    summary.exposedCementationFraction =
        totalThickness > 0.0 ? std::clamp(layer.cementationFraction[columnIndex], 0.0F, 1.0F) : 0.0F;
    summary.exposedBrittleDamageFraction =
        totalThickness > 0.0 ? std::clamp(layer.brittleDamageFraction[columnIndex], 0.0F, 1.0F) : 0.0F;
    return true;
}

inline void evaluatePorousOrSedimentaryHorizonThicknessAndResistance(double mafic, double felsic, double silicate,
                                                                     double coarse, double fine, double carbonateRock,
                                                                     double evaporite, double iron, double poreFluid,
                                                                     double porosity, double sedimentaryAttenuation,
                                                                     double& bulkThicknessOut,
                                                                     double& thermalResistanceOut) noexcept {
    const double silicateVolume = mafic * inverseMaficDensity + felsic * inverseFelsicDensity;
    const double clasticMass = coarse + fine;
    const double crystallineShare = silicate > 0.0 ? (std::max(0.0, silicate - clasticMass) / silicate) : 0.0;
    const double crystallineMaficVolume = (mafic * crystallineShare) * inverseMaficDensity;
    const double crystallineFelsicVolume = (felsic * crystallineShare) * inverseFelsicDensity;
    const double clasticSolidVolume =
        std::max(0.0, silicateVolume - (crystallineMaficVolume + crystallineFelsicVolume));
    const double coarseVolume = clasticMass > 0.0 ? (clasticSolidVolume * (coarse / clasticMass)) : 0.0;
    const double fineVolume = clasticMass > 0.0 ? (clasticSolidVolume * (fine / clasticMass)) : 0.0;
    const double carbonateVolume = carbonateRock * inverseCarbonateDensity;
    const double evaporiteVolume = evaporite * inverseEvaporiteDensity;
    const double ironVolume = iron * inverseIronDensity;
    const double solidVolume = silicateVolume + carbonateVolume + evaporiteVolume + ironVolume;

    const double baseBulkThickness = solidVolume > 0.0 ? (solidVolume / std::max(1.0 - porosity, 0.05)) : 0.0;
    const double poreCapacity =
        std::max(0.0, baseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
    const double poreSaturation =
        poreCapacity > 0.0 ? std::clamp(poreFluid / poreCapacity, 0.0, 1.0) : (poreFluid > 0.0 ? 1.0 : 0.0);
    const double excessFluidVolume = std::max(0.0, poreFluid - poreCapacity) * inversePoreFluidDensity;
    const double bulkThickness = baseBulkThickness + excessFluidVolume;

    double effectiveConductivity = maficMatrixThermalConductivityWattsPerMeterKelvin;
    if (solidVolume > 0.0) {
        const double matrixConductivity =
            std::max((crystallineMaficVolume * maficMatrixThermalConductivityWattsPerMeterKelvin +
                      crystallineFelsicVolume * felsicMatrixThermalConductivityWattsPerMeterKelvin +
                      coarseVolume * coarseClasticMatrixThermalConductivityWattsPerMeterKelvin +
                      fineVolume * fineClasticMatrixThermalConductivityWattsPerMeterKelvin +
                      carbonateVolume * carbonateMatrixThermalConductivityWattsPerMeterKelvin +
                      evaporiteVolume * evaporiteMatrixThermalConductivityWattsPerMeterKelvin +
                      ironVolume * surfaceIronMatrixThermalConductivityWattsPerMeterKelvin) /
                         solidVolume,
                     0.1);
        const double poreConductivity =
            std::max(dryPoreThermalConductivityWattsPerMeterKelvin +
                         poreSaturation * (liquidWaterPoreThermalConductivityWattsPerMeterKelvin -
                                           dryPoreThermalConductivityWattsPerMeterKelvin),
                     0.01);
        const double porousConductivity =
            porosity > 0.0 ? (matrixConductivity * std::exp(porosity * std::log(poreConductivity / matrixConductivity)))
                           : matrixConductivity;
        const double sedimentaryVolumeFraction =
            std::clamp((clasticSolidVolume + carbonateVolume + evaporiteVolume) / solidVolume, 0.0, 1.0);
        const double temperatureAttenuation =
            (1.0 - sedimentaryVolumeFraction) + sedimentaryVolumeFraction * sedimentaryAttenuation;
        effectiveConductivity =
            std::max(minimumHorizonThermalConductivityWattsPerMeterKelvin, porousConductivity * temperatureAttenuation);
    }
    bulkThicknessOut = bulkThickness;
    thermalResistanceOut = bulkThickness / std::max(effectiveConductivity, 1.0e-3);
}

inline void evaluateHorizonThicknessAndResistanceFromConstituents(
    double mafic, double felsic, double silicate, double coarse, double fine, double carbonateCarbonDioxide,
    double carbonateRock, double evaporite, double iron, double poreFluid, double solidMass, double porosity,
    double sedimentaryAttenuation, double& bulkThicknessOut, double& thermalResistanceOut) noexcept {
    const bool pureCrystalline = !(porosity > 0.0) && !(coarse > 0.0) && !(fine > 0.0) &&
                                 !(carbonateCarbonDioxide > 0.0) && !(evaporite > 0.0) && !(poreFluid > 0.0);
    if (pureCrystalline) {
        if (!(solidMass > 0.0)) {
            bulkThicknessOut = 0.0;
            thermalResistanceOut = 0.0;
            return;
        }
        bulkThicknessOut = mafic * inverseMaficDensity + felsic * inverseFelsicDensity + iron * inverseIronDensity;
        const double conductivity = (mafic * maficMatrixThermalConductivityWattsPerMeterKelvin +
                                     felsic * felsicMatrixThermalConductivityWattsPerMeterKelvin +
                                     iron * surfaceIronMatrixThermalConductivityWattsPerMeterKelvin) /
                                    solidMass;
        thermalResistanceOut = bulkThicknessOut / std::max(conductivity, 1.0e-3);
        return;
    }
    evaluatePorousOrSedimentaryHorizonThicknessAndResistance(
        mafic, felsic, silicate, coarse, fine, carbonateRock, evaporite, iron, poreFluid, porosity,
        sedimentaryAttenuation, bulkThicknessOut, thermalResistanceOut);
}

[[nodiscard]] inline double evaluateHorizonBulkThicknessFromConstituents(double mafic, double felsic, double coarse,
                                                                         double fine, double carbonateCarbonDioxide,
                                                                         double carbonateRock, double evaporite,
                                                                         double iron, double poreFluid,
                                                                         double porosity) noexcept {
    const bool pureCrystalline = !(porosity > 0.0) && !(coarse > 0.0) && !(fine > 0.0) &&
                                 !(carbonateCarbonDioxide > 0.0) && !(evaporite > 0.0) && !(poreFluid > 0.0);
    if (pureCrystalline) {
        return mafic * inverseMaficDensity + felsic * inverseFelsicDensity + iron * inverseIronDensity;
    }
    const double solidVolume = mafic * inverseMaficDensity + felsic * inverseFelsicDensity +
                               carbonateRock * inverseCarbonateDensity + evaporite * inverseEvaporiteDensity +
                               iron * inverseIronDensity;
    const double baseBulkThickness = solidVolume > 0.0 ? (solidVolume / std::max(1.0 - porosity, 0.05)) : 0.0;
    const double poreCapacity =
        std::max(0.0, baseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
    const double excessFluidVolume = std::max(0.0, poreFluid - poreCapacity) * inversePoreFluidDensity;
    return baseBulkThickness + excessFluidVolume;
}

} // namespace derivean::simulation::columnStratigraphy::detail
