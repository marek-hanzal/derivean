#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

struct ColumnSilicateErosionGeometry {
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double silicateMassKilograms = 0.0;
    double totalCrustMassKilograms = 0.0;
    double silicateVolumeCubicMeters = 0.0;
    double silicateDensityKilogramsPerCubicMeter = 0.0;
    double felsicSilicateFraction = 0.0;
    double silicateExposureFraction = 0.0;
    double airyBuoyancyFactor = 0.0;
    double erodibleSilicateMassKilograms = 0.0;
};

[[nodiscard]] inline ColumnSilicateErosionGeometry evaluateColumnSilicateErosionGeometry(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double cellAreaSquareMeters) noexcept {
    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double inverseBasaltDensity = 1.0 / planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double inverseFelsicDensity = 1.0 / planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double inverseIronDensity = 1.0 / planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double basaltBuoyancy =
        (mantleDensity - planetColumns::referenceBasaltDensityKilogramsPerCubicMeter) / mantleDensity;
    constexpr double felsicBuoyancy =
        (mantleDensity - planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) / mantleDensity;

    ColumnSilicateErosionGeometry geometry{};
    geometry.basaltMassKilograms = columns.basaltMassKilograms[cellIndex];
    geometry.felsicMassKilograms = columns.felsicMassKilograms[cellIndex];
    const double surfaceIronMass = columns.surfaceIronMassKilograms[cellIndex];
    geometry.silicateMassKilograms = geometry.basaltMassKilograms + geometry.felsicMassKilograms;
    geometry.totalCrustMassKilograms = geometry.silicateMassKilograms + surfaceIronMass;
    if (!(geometry.silicateMassKilograms > 0.0)) {
        return geometry;
    }

    const double basaltVolume = geometry.basaltMassKilograms * inverseBasaltDensity;
    const double felsicVolume = geometry.felsicMassKilograms * inverseFelsicDensity;
    geometry.silicateVolumeCubicMeters = basaltVolume + felsicVolume;
    if (!(geometry.silicateVolumeCubicMeters > 0.0)) {
        return geometry;
    }

    geometry.silicateDensityKilogramsPerCubicMeter =
        geometry.silicateMassKilograms / geometry.silicateVolumeCubicMeters;
    geometry.felsicSilicateFraction =
        std::clamp(geometry.felsicMassKilograms / geometry.silicateMassKilograms, 0.0, 1.0);
    const double totalCrustVolume = geometry.silicateVolumeCubicMeters + surfaceIronMass * inverseIronDensity;
    geometry.silicateExposureFraction =
        totalCrustVolume > 0.0 ? std::clamp(geometry.silicateVolumeCubicMeters / totalCrustVolume, 0.0, 1.0) : 0.0;
    geometry.airyBuoyancyFactor =
        (basaltBuoyancy * basaltVolume + felsicBuoyancy * felsicVolume) / geometry.silicateVolumeCubicMeters;

    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double silicateThicknessMeters = geometry.silicateVolumeCubicMeters / clampedArea;
    if (silicateThicknessMeters > minimumErodibleSilicateCrustThicknessMeters) {
        const double erodibleFraction = std::clamp(
            (silicateThicknessMeters - minimumErodibleSilicateCrustThicknessMeters) / silicateThicknessMeters, 0.0,
            1.0);
        geometry.erodibleSilicateMassKilograms = geometry.silicateMassKilograms * erodibleFraction;
    }
    return geometry;
}

// Commits strictly conserved silicate mass and crustal internal energy deltas to one column and refreshes invertible
// crustal temperature and partial-melt fraction via exact enthalpy inversion.
inline void commitColumnErosionDeltasAndRefreshThermodynamics(planetColumns::PlanetColumns& columns,
                                                              std::uint32_t cellIndex, double deltaBasaltKilograms,
                                                              double deltaFelsicKilograms,
                                                              double deltaCrustEnergyJoules) noexcept {
    if (deltaBasaltKilograms == 0.0 && deltaFelsicKilograms == 0.0 && deltaCrustEnergyJoules == 0.0) {
        return;
    }
    columns.basaltMassKilograms[cellIndex] =
        std::max(0.0, columns.basaltMassKilograms[cellIndex] + deltaBasaltKilograms);
    columns.felsicMassKilograms[cellIndex] =
        std::max(0.0, columns.felsicMassKilograms[cellIndex] + deltaFelsicKilograms);
    columns.crustInternalEnergyJoules[cellIndex] =
        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaCrustEnergyJoules);

    const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] + columns.felsicMassKilograms[cellIndex] +
                                    columns.surfaceIronMassKilograms[cellIndex];
    if (updatedCrustMass > 0.0) {
        const double felsicFraction = std::clamp(columns.felsicMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
        const double ironFraction =
            std::clamp(columns.surfaceIronMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
        const auto phaseProperties = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
        const auto thermalState = planetColumns::invertCrustSpecificEnthalpyWithProperties(
            columns.crustInternalEnergyJoules[cellIndex] / updatedCrustMass, phaseProperties);
        columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
        columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
    }
}

// Commits strictly conserved silicate mass, crustal internal energy, rock-cycle lithology provenance, proportional
// volcanic edifice erosion, and optional glacial excavation depth to one column.
inline void commitColumnErosionAndLithologyDeltas(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                  double deltaBasaltKilograms, double deltaFelsicKilograms,
                                                  double deltaCrustEnergyJoules, double deltaCoarseKilograms,
                                                  double deltaFineKilograms, double deltaCarbonateKilograms,
                                                  double depositedFreshSedimentKilograms, double erodedRockDepthMeters,
                                                  double addedGlacialErosionDepthMeters = 0.0,
                                                  double deltaSoilKilograms = 0.0) noexcept {
    if (deltaBasaltKilograms == 0.0 && deltaFelsicKilograms == 0.0 && deltaCrustEnergyJoules == 0.0 &&
        deltaCoarseKilograms == 0.0 && deltaFineKilograms == 0.0 && deltaCarbonateKilograms == 0.0 &&
        depositedFreshSedimentKilograms == 0.0 && erodedRockDepthMeters == 0.0 &&
        addedGlacialErosionDepthMeters == 0.0 && deltaSoilKilograms == 0.0) {
        return;
    }
    commitColumnErosionDeltasAndRefreshThermodynamics(columns, cellIndex, deltaBasaltKilograms, deltaFelsicKilograms,
                                                      deltaCrustEnergyJoules);
    columns.coarseSiliciclasticMassKilograms[cellIndex] =
        std::max(0.0, columns.coarseSiliciclasticMassKilograms[cellIndex] + deltaCoarseKilograms);
    columns.fineSiliciclasticMassKilograms[cellIndex] =
        std::max(0.0, columns.fineSiliciclasticMassKilograms[cellIndex] + deltaFineKilograms);
    if (deltaSoilKilograms != 0.0 && cellIndex < columns.soilRegolithMassKilograms.size()) {
        columns.soilRegolithMassKilograms[cellIndex] =
            std::max(0.0, columns.soilRegolithMassKilograms[cellIndex] + deltaSoilKilograms);
    }
    const double previousCarbonate = columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex];
    columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex] =
        std::max(0.0, previousCarbonate + deltaCarbonateKilograms);
    planetColumns::scaleBiogenicCarbonateProportionally(columns, cellIndex, previousCarbonate);
    planetColumns::erodeColumnVolcanicEdifices(columns, cellIndex, erodedRockDepthMeters);
    if (addedGlacialErosionDepthMeters > 0.0) {
        columns.glacialErosionDepthMeters[cellIndex] =
            std::min(planetColumns::maximumGlacialErosionDepthMeters,
                     columns.glacialErosionDepthMeters[cellIndex] + addedGlacialErosionDepthMeters);
    }
    if (depositedFreshSedimentKilograms > 0.0) {
        const double updatedSedimentMass = planetColumns::computeColumnSedimentMassKilograms(columns, cellIndex);
        const double survivingPriorSediment = std::max(0.0, updatedSedimentMass - depositedFreshSedimentKilograms);
        planetColumns::blendColumnSedimentLithification(columns, cellIndex, survivingPriorSediment,
                                                        depositedFreshSedimentKilograms, 0.0);
    }
    planetColumns::clampColumnRockCycleBounds(columns, cellIndex);
}

// Converts deposited siliciclastic, stoichiometric carbonate, and alluvial soil masses [kg] into equivalent bulk
// sediment burial volume [m^3] using the canonical lithology densities in CrustalLithologyTransferHelpers.hpp.
[[nodiscard]] inline double computeDepositedSedimentVolumeCubicMeters(double coarseKilograms, double fineKilograms,
                                                                      double carbonateCarbonDioxideKilograms,
                                                                      double soilKilograms = 0.0) noexcept {
    const double coarseVolumeCubicMeters =
        std::max(0.0, coarseKilograms) / planetColumns::coarseSiliciclasticDensityKilogramsPerCubicMeter;
    const double fineVolumeCubicMeters =
        std::max(0.0, fineKilograms) / planetColumns::fineSiliciclasticDensityKilogramsPerCubicMeter;
    const double carbonateVolumeCubicMeters =
        planetColumns::computeStoichiometricCarbonateMassKilograms(carbonateCarbonDioxideKilograms) /
        planetColumns::carbonateRockDensityKilogramsPerCubicMeter;
    const double soilVolumeCubicMeters =
        std::max(0.0, soilKilograms) / planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    return coarseVolumeCubicMeters + fineVolumeCubicMeters + carbonateVolumeCubicMeters + soilVolumeCubicMeters;
}

} // namespace derivean::simulation::columnErosion::detail
