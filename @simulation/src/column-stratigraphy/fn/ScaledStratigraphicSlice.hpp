#pragma once

#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvectionPointers.hpp"
#include "column-stratigraphy/schema/HorizonDominantLithology.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnStratigraphy::detail {

// Register-resident scaled constituent slice evaluated directly from snapshot layer pointers without building or
// clamping a temporary 160-byte StratigraphicHorizonUnit struct.
struct ScaledStratigraphicSlice {
    double maficMassPerArea = 0.0;
    double felsicMassPerArea = 0.0;
    double coarseClasticMassPerArea = 0.0;
    double fineClasticMassPerArea = 0.0;
    double carbonateCarbonDioxideMassPerArea = 0.0;
    double evaporiteMassPerArea = 0.0;
    double surfaceIronMassPerArea = 0.0;
    double poreFluidMassPerArea = 0.0;
    double dissolvedCarbonateSoluteMassPerArea = 0.0;
    double dissolvedSilicaAndIronSoluteMassPerArea = 0.0;
    double dissolvedHaliteSaltsSoluteMassPerArea = 0.0;
    double solidBulkMassPerArea = 0.0;
    double totalBulkMassPerArea = 0.0;
    double solidGrainVolumePerAreaMeters = 0.0;
    double bulkThicknessMeters = 0.0;
    HorizonDominantLithology dominantLithology = HorizonDominantLithology::Empty;
    bool isCrystallineDominated = true;
};

[[nodiscard]] inline HorizonDominantLithology classifyDominantLithologyFromMasses(double mafic, double felsic,
                                                                                  double coarse, double fine,
                                                                                  double carbonateRock,
                                                                                  double evaporite,
                                                                                  double surfaceIron) noexcept {
    const double silicate = mafic + felsic;
    const double crystallineSilicate = std::max(0.0, silicate - (coarse + fine));
    const double crystallineShare = silicate > 0.0 ? (crystallineSilicate / silicate) : 0.0;
    const double crystallineMafic = mafic * crystallineShare;
    const double crystallineFelsic = felsic * crystallineShare;

    HorizonDominantLithology dominant = HorizonDominantLithology::Empty;
    double maximumMass = 0.0;
    const auto consider = [&](double candidateMass, HorizonDominantLithology candidateLithology) noexcept {
        if (candidateMass > maximumMass) {
            maximumMass = candidateMass;
            dominant = candidateLithology;
        }
    };
    consider(crystallineMafic, HorizonDominantLithology::CrystallineMafic);
    consider(crystallineFelsic, HorizonDominantLithology::CrystallineFelsic);
    consider(coarse, HorizonDominantLithology::CoarseClastic);
    consider(fine, HorizonDominantLithology::FineClastic);
    consider(carbonateRock, HorizonDominantLithology::Carbonate);
    consider(evaporite, HorizonDominantLithology::Evaporite);
    consider(surfaceIron, HorizonDominantLithology::MetallicIron);
    return dominant;
}

#if defined(__clang__) || defined(__GNUC__)
[[gnu::always_inline]]
#endif
[[nodiscard]] inline ScaledStratigraphicSlice buildScaledStratigraphicSliceFromLayerPointers(
    const StratigraphicLayerAdvectionReadPointers& layer, std::size_t columnIndex, double basaltScale,
    double felsicScale, double ironScale, double volatileScale,
    std::uint8_t activeConstituentMask = stratigraphyConstituentAllBits) noexcept {
    ScaledStratigraphicSlice slice{};
    const double sourceMafic = layer.maficMassPerArea[columnIndex];
    const double sourceFelsic = layer.felsicMassPerArea[columnIndex];
    const double sourceSilicate = sourceMafic + sourceFelsic;
    slice.maficMassPerArea = std::max(0.0, sourceMafic * basaltScale);
    slice.felsicMassPerArea = std::max(0.0, sourceFelsic * felsicScale);
    const double scaledSilicate = slice.maficMassPerArea + slice.felsicMassPerArea;

    if ((activeConstituentMask & stratigraphyConstituentClasticBit) != 0U) {
        const double sourceCoarse = layer.coarseClasticMassPerArea[columnIndex];
        const double sourceFine = layer.fineClasticMassPerArea[columnIndex];
        if (sourceCoarse > 0.0 || sourceFine > 0.0) {
            const double clasticScale = sourceSilicate > 0.0 ? std::max(0.0, scaledSilicate / sourceSilicate) : 0.0;
            double coarse = std::max(0.0, sourceCoarse * clasticScale);
            double fine = std::max(0.0, sourceFine * clasticScale);
            const double totalClastic = coarse + fine;
            if (totalClastic > scaledSilicate) {
                if (scaledSilicate > 0.0) {
                    const double clampScale = scaledSilicate / totalClastic;
                    coarse = std::min(scaledSilicate, coarse * clampScale);
                    fine = std::max(0.0, std::min(fine * clampScale, scaledSilicate - coarse));
                } else {
                    coarse = 0.0;
                    fine = 0.0;
                }
            }
            slice.coarseClasticMassPerArea = coarse;
            slice.fineClasticMassPerArea = fine;
        }
    }

    if (volatileScale > 0.0) {
        if ((activeConstituentMask & stratigraphyConstituentCarbonateBit) != 0U) {
            slice.carbonateCarbonDioxideMassPerArea =
                std::max(0.0, layer.carbonateCarbonDioxideMassPerArea[columnIndex] * volatileScale);
        }
        if ((activeConstituentMask & stratigraphyConstituentEvaporiteBit) != 0U) {
            slice.evaporiteMassPerArea = std::max(0.0, layer.evaporiteMassPerArea[columnIndex] * volatileScale);
        }
        if ((activeConstituentMask & stratigraphyConstituentPoreFluidBit) != 0U) {
            slice.poreFluidMassPerArea = std::max(0.0, layer.poreFluidMassPerArea[columnIndex] * volatileScale);
        }
        if ((activeConstituentMask & stratigraphyConstituentDissolvedSoluteBit) != 0U) {
            slice.dissolvedCarbonateSoluteMassPerArea =
                std::max(0.0, layer.dissolvedCarbonateSoluteMassPerArea[columnIndex] * volatileScale);
            slice.dissolvedSilicaAndIronSoluteMassPerArea =
                std::max(0.0, layer.dissolvedSilicaAndIronSoluteMassPerArea[columnIndex] * volatileScale);
            slice.dissolvedHaliteSaltsSoluteMassPerArea =
                std::max(0.0, layer.dissolvedHaliteSaltsSoluteMassPerArea[columnIndex] * volatileScale);
        }
    }
    if ((activeConstituentMask & stratigraphyConstituentSurfaceIronBit) != 0U && ironScale > 0.0) {
        slice.surfaceIronMassPerArea = std::max(0.0, layer.surfaceIronMassPerArea[columnIndex] * ironScale);
    }

    const double carbonateRock =
        slice.carbonateCarbonDioxideMassPerArea * stoichiometricCarbonateMassPerCarbonDioxideMass;
    const double dissolvedSolute = slice.dissolvedCarbonateSoluteMassPerArea +
                                   slice.dissolvedSilicaAndIronSoluteMassPerArea +
                                   slice.dissolvedHaliteSaltsSoluteMassPerArea;
    slice.solidBulkMassPerArea =
        scaledSilicate + carbonateRock + slice.evaporiteMassPerArea + slice.surfaceIronMassPerArea;
    slice.totalBulkMassPerArea = slice.solidBulkMassPerArea + slice.poreFluidMassPerArea + dissolvedSolute;
    if (!(slice.totalBulkMassPerArea > 0.0)) {
        return slice;
    }

    const double sedimentMass =
        slice.coarseClasticMassPerArea + slice.fineClasticMassPerArea + carbonateRock + slice.evaporiteMassPerArea;
    const bool pureCrystalline = !(sedimentMass > 0.0);
    slice.isCrystallineDominated = pureCrystalline || (slice.solidBulkMassPerArea > 0.0 &&
                                                       sedimentMass <= crystallineDominatedMaximumSedimentMassFraction *
                                                                           slice.solidBulkMassPerArea);
    if (pureCrystalline) {
        slice.solidGrainVolumePerAreaMeters = slice.maficMassPerArea * inverseMaficDensity +
                                              slice.felsicMassPerArea * inverseFelsicDensity +
                                              slice.surfaceIronMassPerArea * inverseIronDensity;
        if (slice.maficMassPerArea >= slice.felsicMassPerArea &&
            slice.maficMassPerArea >= slice.surfaceIronMassPerArea && slice.maficMassPerArea > 0.0) {
            slice.dominantLithology = HorizonDominantLithology::CrystallineMafic;
        } else if (slice.felsicMassPerArea >= slice.surfaceIronMassPerArea && slice.felsicMassPerArea > 0.0) {
            slice.dominantLithology = HorizonDominantLithology::CrystallineFelsic;
        } else if (slice.surfaceIronMassPerArea > 0.0) {
            slice.dominantLithology = HorizonDominantLithology::MetallicIron;
        }
    } else {
        slice.solidGrainVolumePerAreaMeters =
            slice.maficMassPerArea * inverseMaficDensity + slice.felsicMassPerArea * inverseFelsicDensity +
            carbonateRock * inverseCarbonateDensity + slice.evaporiteMassPerArea * inverseEvaporiteDensity +
            slice.surfaceIronMassPerArea * inverseIronDensity;
        slice.dominantLithology = classifyDominantLithologyFromMasses(
            slice.maficMassPerArea, slice.felsicMassPerArea, slice.coarseClasticMassPerArea,
            slice.fineClasticMassPerArea, carbonateRock, slice.evaporiteMassPerArea, slice.surfaceIronMassPerArea);
    }

    const double porosity = std::clamp(static_cast<double>(layer.porosityFraction[columnIndex]), 0.0,
                                       static_cast<double>(maximumStratigraphicPorosityFraction));
    if (!(porosity > 0.0) && !(slice.poreFluidMassPerArea > 0.0)) {
        slice.bulkThicknessMeters = slice.solidGrainVolumePerAreaMeters;
    } else {
        const double solidVolume = slice.solidGrainVolumePerAreaMeters;
        const double baseBulkThickness = solidVolume > 0.0 ? (solidVolume / std::max(1.0 - porosity, 0.05)) : 0.0;
        const double poreCapacity =
            std::max(0.0, baseBulkThickness - solidVolume) * poreFluidReferenceDensityKilogramsPerCubicMeter;
        const double excessFluidVolume =
            std::max(0.0, slice.poreFluidMassPerArea - poreCapacity) * inversePoreFluidDensity;
        slice.bulkThicknessMeters = baseBulkThickness + excessFluidVolume;
    }
    return slice;
}

} // namespace derivean::simulation::columnStratigraphy::detail
