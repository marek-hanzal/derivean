#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::surfaceExplorer::detail {

// Bulk rock densities [kg/m^3] and CaCO3/CO2 stoichiometric mass ratio imported from single-source-of-truth simulation
// lithology constants (Sclater & Christie 1980; Morse & Mackenzie 1990; docs/credits.md).
inline constexpr double coarseSiliciclasticDensityKilogramsPerCubicMeter =
    simulation::planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
inline constexpr double fineSiliciclasticDensityKilogramsPerCubicMeter =
    simulation::planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
inline constexpr double carbonateRockDensityKilogramsPerCubicMeter =
    simulation::planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
inline constexpr double soilRegolithDensityKilogramsPerCubicMeter =
    simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
inline constexpr double calciumCarbonateToCarbonDioxideMassRatio =
    simulation::planetColumns::stoichiometricCarbonateMassPerCarbonDioxideMass;
inline constexpr double maximumColumnEvaporiteThicknessMeters = 120.0;
inline constexpr double maximumColumnVolcanicEdificeThicknessMeters = 12'000.0;
inline constexpr double maximumColumnGlacialErosionDepthMeters = 6'000.0;
inline constexpr double freshBasaltAgeLowerSeconds = 10.0e6 * simulation::chronology::secondsPerJulianYear;
inline constexpr double freshBasaltAgeUpperSeconds = 150.0e6 * simulation::chronology::secondsPerJulianYear;

[[nodiscard]] inline double readSafeColumnFieldValue(std::span<const double> values,
                                                     std::uint32_t columnIndex) noexcept {
    if (columnIndex >= values.size()) {
        return 0.0;
    }
    const double value = values[columnIndex];
    return std::isfinite(value) ? value : 0.0;
}

inline void resizeColumnLithologyProcessFields(SurfaceProcessReliefFields& processFields, std::size_t cellCount) {
    processFields.cellSurfaceIronMassFraction.resize(cellCount, 0.0f);
    processFields.cellBasaltFreshness.resize(cellCount, 0.0f);
    processFields.cellCoarseSiliciclasticThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellFineSiliciclasticThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellCarbonateThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellBiogenicCarbonateThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellEvaporiteThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellSedimentLithificationFraction.resize(cellCount, 0.0f);
    processFields.cellMaficVolcanicEdificeThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellFelsicVolcanicEdificeThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellGlacialErosionDepthMeters.resize(cellCount, 0.0f);
    processFields.cellSoilThicknessMeters.resize(cellCount, 0.0f);
    processFields.cellVegetationBiomassKilogramsPerSquareMeter.resize(cellCount, 0.0f);
}

inline void populateColumnLithologyProcessFieldsForCell(const simulation::planetColumns::PlanetColumns& columns,
                                                        double cellAreaSquareMeters, std::uint32_t columnIndex,
                                                        SurfaceProcessReliefFields& processFields) noexcept {
    const double basaltMass = std::max(0.0, readSafeColumnFieldValue(columns.basaltMassKilograms, columnIndex));
    const double felsicMass = std::max(0.0, readSafeColumnFieldValue(columns.felsicMassKilograms, columnIndex));
    const double ironMass = std::max(0.0, readSafeColumnFieldValue(columns.surfaceIronMassKilograms, columnIndex));
    const double totalCrustMass = basaltMass + felsicMass + ironMass;
    processFields.cellSurfaceIronMassFraction[columnIndex] =
        totalCrustMass > 0.0 ? static_cast<float>(std::clamp(ironMass / totalCrustMass, 0.0, 1.0)) : 0.0f;

    const double crustAge = readSafeColumnFieldValue(columns.crustAgeSeconds, columnIndex);
    const double basaltFreshness = (columnIndex < columns.crustAgeSeconds.size() &&
                                    std::isfinite(columns.crustAgeSeconds[columnIndex]) && crustAge >= 0.0)
                                       ? (1.0 - simulation::math::evaluateSmoothStep(
                                                    freshBasaltAgeLowerSeconds, freshBasaltAgeUpperSeconds, crustAge))
                                       : 0.0;
    processFields.cellBasaltFreshness[columnIndex] = static_cast<float>(std::clamp(basaltFreshness, 0.0, 1.0));

    const double safeAreaSquareMeters =
        (std::isfinite(cellAreaSquareMeters) && cellAreaSquareMeters > 0.0) ? cellAreaSquareMeters : 0.0;
    const double inverseArea = safeAreaSquareMeters > 0.0 ? (1.0 / safeAreaSquareMeters) : 0.0;

    const double coarseMass =
        std::max(0.0, readSafeColumnFieldValue(columns.coarseSiliciclasticMassKilograms, columnIndex));
    const double fineMass =
        std::max(0.0, readSafeColumnFieldValue(columns.fineSiliciclasticMassKilograms, columnIndex));
    const double carbonateCarbonDioxideMass =
        std::max(0.0, readSafeColumnFieldValue(columns.crustCarbonateCarbonDioxideMassKilograms, columnIndex));
    const double biogenicCarbonateCarbonDioxideMass =
        std::max(0.0, readSafeColumnFieldValue(columns.biogenicCarbonateCarbonDioxideMassKilograms, columnIndex));

    const double coarseThicknessMeters = (coarseMass * inverseArea) / coarseSiliciclasticDensityKilogramsPerCubicMeter;
    const double fineThicknessMeters = (fineMass * inverseArea) / fineSiliciclasticDensityKilogramsPerCubicMeter;
    const double carbonateThicknessMeters =
        (carbonateCarbonDioxideMass * calciumCarbonateToCarbonDioxideMassRatio * inverseArea) /
        carbonateRockDensityKilogramsPerCubicMeter;
    const double biogenicCarbonateThicknessMeters =
        (biogenicCarbonateCarbonDioxideMass * calciumCarbonateToCarbonDioxideMassRatio * inverseArea) /
        carbonateRockDensityKilogramsPerCubicMeter;

    processFields.cellCoarseSiliciclasticThicknessMeters[columnIndex] =
        std::isfinite(coarseThicknessMeters) ? static_cast<float>(std::max(0.0, coarseThicknessMeters)) : 0.0f;
    processFields.cellFineSiliciclasticThicknessMeters[columnIndex] =
        std::isfinite(fineThicknessMeters) ? static_cast<float>(std::max(0.0, fineThicknessMeters)) : 0.0f;
    processFields.cellCarbonateThicknessMeters[columnIndex] =
        std::isfinite(carbonateThicknessMeters) ? static_cast<float>(std::max(0.0, carbonateThicknessMeters)) : 0.0f;
    processFields.cellBiogenicCarbonateThicknessMeters[columnIndex] =
        std::isfinite(biogenicCarbonateThicknessMeters)
            ? static_cast<float>(std::max(0.0, biogenicCarbonateThicknessMeters))
            : 0.0f;
    processFields.cellEvaporiteThicknessMeters[columnIndex] =
        static_cast<float>(std::clamp(readSafeColumnFieldValue(columns.evaporiteThicknessMeters, columnIndex), 0.0,
                                      maximumColumnEvaporiteThicknessMeters));
    processFields.cellSedimentLithificationFraction[columnIndex] = static_cast<float>(
        std::clamp(readSafeColumnFieldValue(columns.sedimentLithificationFraction, columnIndex), 0.0, 1.0));
    processFields.cellMaficVolcanicEdificeThicknessMeters[columnIndex] = static_cast<float>(
        std::clamp(readSafeColumnFieldValue(columns.maficVolcanicEdificeThicknessMeters, columnIndex), 0.0,
                   maximumColumnVolcanicEdificeThicknessMeters));
    processFields.cellFelsicVolcanicEdificeThicknessMeters[columnIndex] = static_cast<float>(
        std::clamp(readSafeColumnFieldValue(columns.felsicVolcanicEdificeThicknessMeters, columnIndex), 0.0,
                   maximumColumnVolcanicEdificeThicknessMeters));
    processFields.cellGlacialErosionDepthMeters[columnIndex] =
        static_cast<float>(std::clamp(readSafeColumnFieldValue(columns.glacialErosionDepthMeters, columnIndex), 0.0,
                                      maximumColumnGlacialErosionDepthMeters));
    const double soilMass = std::max(0.0, readSafeColumnFieldValue(columns.soilRegolithMassKilograms, columnIndex));
    const double soilThicknessMeters = (soilMass * inverseArea) / soilRegolithDensityKilogramsPerCubicMeter;
    processFields.cellSoilThicknessMeters[columnIndex] =
        std::isfinite(soilThicknessMeters) ? static_cast<float>(std::max(0.0, soilThicknessMeters)) : 0.0f;
    const double vegetationCarbonMass =
        std::max(0.0, readSafeColumnFieldValue(columns.vegetationCarbonMassKilograms, columnIndex));
    const double vegetationBiomassDensity = vegetationCarbonMass * inverseArea;
    processFields.cellVegetationBiomassKilogramsPerSquareMeter[columnIndex] =
        std::isfinite(vegetationBiomassDensity) ? static_cast<float>(std::max(0.0, vegetationBiomassDensity)) : 0.0f;
}

} // namespace derivean::engine::surfaceExplorer::detail
