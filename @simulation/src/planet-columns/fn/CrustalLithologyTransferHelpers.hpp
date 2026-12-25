#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::simulation::planetColumns {

// Stoichiometric CaCO3 / CO2 mass ratio (100.0869 / 44.0095 ~= 2.27421) and reference lithology bulk densities
// (Morse & Mackenzie 1990; Sclater & Christie 1980; Warren 2010; Paola, Heller & Angevine 1992).
inline constexpr double calciumCarbonateMolarMassKilogramsPerMole = 0.1000869;
inline constexpr double stoichiometricCarbonateMassPerCarbonDioxideMass =
    calciumCarbonateMolarMassKilogramsPerMole / atmosphereState::carbonDioxideMolarMassKilogramsPerMole;
inline constexpr double coarseSiliciclasticDensityKilogramsPerCubicMeter = 2'550.0;
inline constexpr double fineSiliciclasticDensityKilogramsPerCubicMeter = 2'400.0;
inline constexpr double soilRegolithDensityKilogramsPerCubicMeter = 1'450.0;
inline constexpr double carbonateRockDensityKilogramsPerCubicMeter = 2710.0;
inline constexpr double evaporiteSaltDensityKilogramsPerCubicMeter = 2160.0;

// Paola, Heller & Angevine (1992) crystalline-basement mechanical clastic sorting bounds:
//   f_coarse = clamp(0.18 + 0.58 * f_felsic * f_energy, 0.08, 0.80).
inline constexpr double basementDetachmentBaseCoarseFraction = 0.18;
inline constexpr double basementDetachmentFelsicEnergyCoarseGain = 0.58;
inline constexpr double minimumClasticCoarseFraction = 0.08;
inline constexpr double maximumClasticCoarseFraction = 0.80;

// Conservative top-down siliciclastic detachment record separating donor cover removal from receiver clastic delivery.
struct SiliciclasticDetachmentSplit {
    double donorRemovedCoarseKilograms = 0.0;
    double donorRemovedFineKilograms = 0.0;
    double transportedCoarseKilograms = 0.0;
    double transportedFineKilograms = 0.0;
};

[[nodiscard]] inline double computeStoichiometricCarbonateMassKilograms(
    double crustCarbonateCarbonDioxideMassKilograms) noexcept {
    return std::max(0.0, crustCarbonateCarbonDioxideMassKilograms) * stoichiometricCarbonateMassPerCarbonDioxideMass;
}

[[nodiscard]] inline double computeColumnSedimentMassKilograms(const PlanetColumns& columns,
                                                               std::size_t columnIndex) noexcept {
    return std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex]) +
           std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex]) +
           computeStoichiometricCarbonateMassKilograms(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
}

[[nodiscard]] inline double computeColumnSedimentThicknessMeters(const PlanetColumns& columns, std::size_t columnIndex,
                                                                 double cellAreaSquareMeters) noexcept {
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double coarseThickness = std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex]) /
                                   (clampedArea * coarseSiliciclasticDensityKilogramsPerCubicMeter);
    const double fineThickness = std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex]) /
                                 (clampedArea * fineSiliciclasticDensityKilogramsPerCubicMeter);
    const double carbonateThickness =
        computeStoichiometricCarbonateMassKilograms(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]) /
        (clampedArea * carbonateRockDensityKilogramsPerCubicMeter);
    return coarseThickness + fineThickness + carbonateThickness;
}

[[nodiscard]] inline double computeBasementDetachmentCoarseFraction(double felsicSilicateFraction,
                                                                    double energySortingFactor) noexcept {
    const double clampedFelsic = std::clamp(felsicSilicateFraction, 0.0, 1.0);
    const double clampedEnergy = std::clamp(energySortingFactor, 0.0, 1.0);
    return std::clamp(basementDetachmentBaseCoarseFraction +
                          basementDetachmentFelsicEnergyCoarseGain * clampedFelsic * clampedEnergy,
                      minimumClasticCoarseFraction, maximumClasticCoarseFraction);
}

// Core top-down cover-stripping helper: strips erodedFromCoverKilograms out of surficial (coarse, fine) cover with
// optional Sternberg comminution, and splits deeper crystalline-basement incision into (coarse, fine) clastics via
// Paola et al. (1992). Guarantees transportedCoarse + transportedFine == detachedSilicateMassKilograms exactly.
[[nodiscard]] inline SiliciclasticDetachmentSplit evaluateSiliciclasticDetachmentFromCoverAndBasement(
    double donorBasaltMassKilograms, double donorFelsicMassKilograms, double donorCoarseMassKilograms,
    double donorFineMassKilograms, double detachedSilicateMassKilograms, double erodedFromCoverKilograms,
    double energySortingFactor, double coarseComminutionFraction = 0.0) noexcept {
    SiliciclasticDetachmentSplit split{};
    if (!(detachedSilicateMassKilograms > 0.0)) {
        return split;
    }
    const double silicateMass = std::max(0.0, donorBasaltMassKilograms) + std::max(0.0, donorFelsicMassKilograms);
    const double clampedCoarse = std::max(0.0, donorCoarseMassKilograms);
    const double clampedFine = std::max(0.0, donorFineMassKilograms);
    const double rawCoverMass = clampedCoarse + clampedFine;
    const double erodedFromCover =
        std::clamp(erodedFromCoverKilograms, 0.0, std::min(detachedSilicateMassKilograms, rawCoverMass));
    const double erodedFromBasement = std::max(0.0, detachedSilicateMassKilograms - erodedFromCover);

    if (erodedFromCover > 0.0 && rawCoverMass > 0.0) {
        const double coarseCoverShare = std::clamp(clampedCoarse / rawCoverMass, 0.0, 1.0);
        split.donorRemovedCoarseKilograms = std::min(clampedCoarse, erodedFromCover * coarseCoverShare);
        split.donorRemovedFineKilograms =
            std::min(clampedFine, std::max(0.0, erodedFromCover - split.donorRemovedCoarseKilograms));
        const double comminutedCoarse =
            split.donorRemovedCoarseKilograms * std::clamp(coarseComminutionFraction, 0.0, 1.0);
        split.transportedCoarseKilograms += split.donorRemovedCoarseKilograms - comminutedCoarse;
        split.transportedFineKilograms += split.donorRemovedFineKilograms + comminutedCoarse;
    }
    if (erodedFromBasement > 0.0) {
        const double felsicFraction =
            silicateMass > 0.0 ? std::clamp(donorFelsicMassKilograms / silicateMass, 0.0, 1.0) : 0.0;
        const double basementCoarse =
            erodedFromBasement * computeBasementDetachmentCoarseFraction(felsicFraction, energySortingFactor);
        split.transportedCoarseKilograms += basementCoarse;
        split.transportedFineKilograms += std::max(0.0, erodedFromBasement - basementCoarse);
    }
    return split;
}

[[nodiscard]] inline SiliciclasticDetachmentSplit evaluateTopDownSiliciclasticDetachment(
    double donorBasaltMassKilograms, double donorFelsicMassKilograms, double donorCoarseMassKilograms,
    double donorFineMassKilograms, double detachedSilicateMassKilograms, double energySortingFactor,
    double coarseComminutionFraction = 0.0) noexcept {
    const double silicateMass = std::max(0.0, donorBasaltMassKilograms) + std::max(0.0, donorFelsicMassKilograms);
    const double coverMass =
        std::min(std::max(0.0, donorCoarseMassKilograms) + std::max(0.0, donorFineMassKilograms), silicateMass);
    return evaluateSiliciclasticDetachmentFromCoverAndBasement(
        donorBasaltMassKilograms, donorFelsicMassKilograms, donorCoarseMassKilograms, donorFineMassKilograms,
        detachedSilicateMassKilograms, std::min(detachedSilicateMassKilograms, coverMass), energySortingFactor,
        coarseComminutionFraction);
}

[[nodiscard]] inline SiliciclasticDetachmentSplit evaluateEdgeProportionSiliciclasticDetachment(
    double donorBasaltMassKilograms, double donorFelsicMassKilograms, double donorCoarseMassKilograms,
    double donorFineMassKilograms, double donorCoverStripRatio, double edgeDetachedSilicateMassKilograms,
    double energySortingFactor, double coarseComminutionFraction = 0.0) noexcept {
    const double erodedFromCover = edgeDetachedSilicateMassKilograms * std::clamp(donorCoverStripRatio, 0.0, 1.0);
    return evaluateSiliciclasticDetachmentFromCoverAndBasement(
        donorBasaltMassKilograms, donorFelsicMassKilograms, donorCoarseMassKilograms, donorFineMassKilograms,
        edgeDetachedSilicateMassKilograms, erodedFromCover, energySortingFactor, coarseComminutionFraction);
}

// Strictly enforces coarseSiliciclastic + fineSiliciclastic + soilRegolith <= basalt + felsic and zeros lithification
// when bare.
inline void clampColumnSiliciclasticSubPartition(PlanetColumns& columns, std::size_t columnIndex) noexcept {
    double coarse = std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex]);
    double fine = std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex]);
    double soil = std::max(0.0, columns.soilRegolithMassKilograms[columnIndex]);
    const double silicateMass = std::max(0.0, columns.basaltMassKilograms[columnIndex]) +
                                std::max(0.0, columns.felsicMassKilograms[columnIndex]);
    const double totalSiliciclastic = coarse + fine + soil;
    if (totalSiliciclastic > silicateMass) {
        if (silicateMass > 0.0) {
            const double scale = silicateMass / totalSiliciclastic;
            coarse = std::min(silicateMass, coarse * scale);
            fine = std::max(0.0, std::min(fine * scale, silicateMass - coarse));
            soil = std::max(0.0, std::min(soil * scale, silicateMass - coarse - fine));
        } else {
            coarse = 0.0;
            fine = 0.0;
            soil = 0.0;
        }
    }
    columns.coarseSiliciclasticMassKilograms[columnIndex] = coarse;
    columns.fineSiliciclasticMassKilograms[columnIndex] = fine;
    columns.soilRegolithMassKilograms[columnIndex] = soil;
    const double carbonateMass =
        computeStoichiometricCarbonateMassKilograms(columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
    columns.sedimentLithificationFraction[columnIndex] =
        (coarse + fine + carbonateMass > 0.0) ? std::clamp(columns.sedimentLithificationFraction[columnIndex], 0.0, 1.0)
                                              : 0.0;
}

// Enforces all canonical PlanetColumns bounds for rock-cycle, volcanic edifice, and glacial arrays on one column.
inline void clampColumnRockCycleBounds(PlanetColumns& columns, std::size_t columnIndex) noexcept {
    columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] =
        std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
    clampBiogenicCarbonateToCrustCarbonate(columns, columnIndex);
    columns.evaporiteThicknessMeters[columnIndex] =
        std::clamp(columns.evaporiteThicknessMeters[columnIndex], 0.0, maximumEvaporiteThicknessMeters);
    columns.maficVolcanicEdificeThicknessMeters[columnIndex] = std::clamp(
        columns.maficVolcanicEdificeThicknessMeters[columnIndex], 0.0, maximumVolcanicEdificeThicknessMeters);
    columns.felsicVolcanicEdificeThicknessMeters[columnIndex] = std::clamp(
        columns.felsicVolcanicEdificeThicknessMeters[columnIndex], 0.0, maximumVolcanicEdificeThicknessMeters);
    columns.glacialErosionDepthMeters[columnIndex] =
        std::clamp(columns.glacialErosionDepthMeters[columnIndex], 0.0, maximumGlacialErosionDepthMeters);
    clampColumnSiliciclasticSubPartition(columns, columnIndex);
}

// Erodes mafic and felsic constructive volcanic edifices proportionally when surficial rock thickness is denuded.
inline void erodeColumnVolcanicEdifices(PlanetColumns& columns, std::size_t columnIndex,
                                        double erodedRockDepthMeters) noexcept {
    if (!(erodedRockDepthMeters > 0.0)) {
        return;
    }
    const double mafic = std::max(0.0, columns.maficVolcanicEdificeThicknessMeters[columnIndex]);
    const double felsic = std::max(0.0, columns.felsicVolcanicEdificeThicknessMeters[columnIndex]);
    const double totalEdifice = mafic + felsic;
    if (!(totalEdifice > 0.0)) {
        return;
    }
    const double remainingFraction = std::clamp((totalEdifice - erodedRockDepthMeters) / totalEdifice, 0.0, 1.0);
    columns.maficVolcanicEdificeThicknessMeters[columnIndex] = mafic * remainingFraction;
    columns.felsicVolcanicEdificeThicknessMeters[columnIndex] = felsic * remainingFraction;
}

// Mass-weighted blend of sedimentLithificationFraction when sediment of known maturity is deposited on a column.
inline void blendColumnSedimentLithification(PlanetColumns& columns, std::size_t columnIndex,
                                             double existingSedimentMassKilograms, double addedSedimentMassKilograms,
                                             double incomingLithificationFraction) noexcept {
    if (!(addedSedimentMassKilograms > 0.0)) {
        return;
    }
    const double existingMass = std::max(0.0, existingSedimentMassKilograms);
    const double existingLithification = std::clamp(columns.sedimentLithificationFraction[columnIndex], 0.0, 1.0);
    const double incomingLithification = std::clamp(incomingLithificationFraction, 0.0, 1.0);
    columns.sedimentLithificationFraction[columnIndex] =
        std::clamp((existingMass * existingLithification + addedSedimentMassKilograms * incomingLithification) /
                       (existingMass + addedSedimentMassKilograms),
                   0.0, 1.0);
}

// Attenuates surficial siliciclastic cover, evaporites, volcanic edifices, and glacial relief on ridge resurfacing or
// subduction recycling without destroying global crustCarbonateCarbonDioxideMassKilograms (reconciled by atmosphere).
inline void attenuateColumnLithologyOnResurfacing(PlanetColumns& columns, std::size_t columnIndex,
                                                  double resurfacingFraction) noexcept {
    if (!(resurfacingFraction > 0.0)) {
        return;
    }
    const double retention = std::clamp(1.0 - resurfacingFraction, 0.0, 1.0);
    columns.coarseSiliciclasticMassKilograms[columnIndex] *= retention;
    columns.fineSiliciclasticMassKilograms[columnIndex] *= retention;
    columns.soilRegolithMassKilograms[columnIndex] *= retention;
    if (columnIndex < columns.biogenicCarbonateCarbonDioxideMassKilograms.size()) {
        columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] *= retention;
    }
    columns.evaporiteThicknessMeters[columnIndex] *= retention;
    columns.maficVolcanicEdificeThicknessMeters[columnIndex] *= retention;
    columns.felsicVolcanicEdificeThicknessMeters[columnIndex] *= retention;
    columns.glacialErosionDepthMeters[columnIndex] *= retention;
    clampColumnRockCycleBounds(columns, columnIndex);
}

} // namespace derivean::simulation::planetColumns
