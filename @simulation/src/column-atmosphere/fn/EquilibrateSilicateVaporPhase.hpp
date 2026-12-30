#pragma once

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-atmosphere/fn/EquilibrateAtmosphericVaporPhases.hpp"
#include "column-atmosphere/fn/EvolveColumnAtmosphereInternal.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "column-atmosphere/schema/VaporPhaseEquilibriumDelta.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

// Reusable thread-local scratch workspace for coupled atmosphere/surface vapor-phase equilibrium iterations,
// preserving vector capacities across iterations and steps while resetting all state cleanly before each run.
struct AtmospherePhaseClosureWorkspace {
    std::vector<double> condensationWeights;
    std::vector<double> evaporationWeights;
    std::vector<double> closureCondensationWeights;
    std::vector<double> closureEvaporationWeights;
    std::vector<double> withdrawnPerColumn;
    std::vector<double> lostIcePerColumn;
    std::vector<double> localCoolingJoules;
    std::vector<double> bufferWeights;
    std::vector<double> hotVaporizeWeights;
    std::vector<double> hotVaporizeMaximumRemovalKilograms;
    std::vector<double> condensationBasaltWeights;
    std::vector<double> appliedBasaltDelta;
    std::vector<double> localEnthalpy;
    std::vector<double> hotSilicateAreas;
    std::vector<double> hotSilicateInitialTemperatures;
    std::vector<double> hotSilicateBasaltMasses;
    std::vector<double> hotSilicateChunkPressureSums;
    std::vector<double> hotSilicateChunkDerivativeSums;
    std::vector<double> hotSilicateChunkVaporizingBasaltSums;
    double condensationLatentEnergyScaleJoules = 0.0;
    double evaporationLatentEnergyScaleJoules = 0.0;
    double closureCondensationLatentScaleJoules = 0.0;
    double closureEvaporationLatentScaleJoules = 0.0;
    bool hasWaterCondensation = false;
    bool hasWaterEvaporation = false;
    bool hasSilicatePhaseChange = false;
    bool closureHadWaterCondensation = false;
    bool closureHadWaterEvaporation = false;

    void resetForRun() noexcept {
        resetForIteration();
        closureCondensationWeights.clear();
        closureEvaporationWeights.clear();
        closureCondensationLatentScaleJoules = 0.0;
        closureEvaporationLatentScaleJoules = 0.0;
        closureHadWaterCondensation = false;
        closureHadWaterEvaporation = false;
    }

    void resetForIteration() noexcept {
        condensationWeights.clear();
        evaporationWeights.clear();
        condensationLatentEnergyScaleJoules = 0.0;
        evaporationLatentEnergyScaleJoules = 0.0;
        hasWaterCondensation = false;
        hasWaterEvaporation = false;
        hasSilicatePhaseChange = false;
    }
};

// Local hot-column Hertz-Knudsen silicate rock-vapor Dalton equilibrium (Stewart et al. 2019; Zahnle et al. 2007).
// Skips the 655 KB hot-silicate weight zero-fill entirely when no column reaches 1200 K and silicate vapor is zero.
inline void equilibrateSilicateVaporPhase(planetColumns::PlanetColumns& columns,
                                          const GlobalColumnSurfaceSummary& surface,
                                          double gravityMetersPerSecondSquared, core::WorkQueue* workQueue,
                                          AtmospherePhaseClosureWorkspace& workspace,
                                          VaporPhaseEquilibriumDelta& deltaInOut) {
    auto& atmosphere = columns.atmosphere;
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const double surfaceArea = surface.totalSurfaceAreaSquareMeters;
    const double currentSilicateVapor = std::max(0.0, atmosphere.atmosphericSilicateVaporMassKilograms);

    std::uint32_t firstHotColumnIndex = cellCount;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.surfaceTemperatureKelvin[cellIndex] >= 1200.0) {
            firstHotColumnIndex = cellIndex;
            break;
        }
    }
    if (firstHotColumnIndex == cellCount && !(currentSilicateVapor > 0.0)) {
        return;
    }

    double areaWeightedSilicateSaturation = 0.0;
    double hotVaporizingBasaltMass = 0.0;
    bool initializedHotVaporizeBuffers = false;
    for (std::uint32_t cellIndex = firstHotColumnIndex; cellIndex < cellCount; ++cellIndex) {
        const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
        if (surfaceTemperature < 1200.0) {
            continue;
        }
        const double area = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
        const double localSaturation = computeSilicateSaturationVaporPressurePascals(surfaceTemperature);
        areaWeightedSilicateSaturation += area * localSaturation;
        if (surfaceTemperature > 2200.0 && columns.basaltMassKilograms[cellIndex] > 0.0) {
            const ColumnCrustThermalCapacity capacity = computeColumnCrustThermalCapacity(columns, cellIndex);
            const double availableWithdrawal =
                computeAvailableColumnCrustWithdrawalJoules(columns, cellIndex, capacity);
            const double specificVaporEnthalpy =
                computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(surfaceTemperature);
            const double thermallyRemovableBasalt =
                specificVaporEnthalpy > 0.0 ? (0.85 * availableWithdrawal / specificVaporEnthalpy) : 0.0;
            const double removableBasalt =
                std::min(maximumSilicateVaporCrustMassFraction * columns.basaltMassKilograms[cellIndex],
                         thermallyRemovableBasalt);
            if (removableBasalt > 0.0) {
                if (!initializedHotVaporizeBuffers) {
                    workspace.hotVaporizeWeights.assign(cellCount, 0.0);
                    workspace.hotVaporizeMaximumRemovalKilograms.assign(cellCount, 0.0);
                    initializedHotVaporizeBuffers = true;
                }
                hotVaporizingBasaltMass += removableBasalt;
                workspace.hotVaporizeWeights[cellIndex] = area * localSaturation;
                workspace.hotVaporizeMaximumRemovalKilograms[cellIndex] = removableBasalt;
            }
        }
    }

    const double effectiveSilicateSaturation = areaWeightedSilicateSaturation / std::max(surfaceArea, 1.0);
    const double desiredSilicateVapor = computeDaltonSaturatedSilicateVaporMassKilograms(
        atmosphere.atmosphericWaterVaporMassKilograms, atmosphere.atmosphericCarbonDioxideMassKilograms,
        atmosphere.atmosphericNitrogenMassKilograms, effectiveSilicateSaturation, surfaceArea,
        gravityMetersPerSecondSquared, atmosphere.atmosphericOxygenMassKilograms);
    const double targetSilicateVapor =
        std::min(desiredSilicateVapor,
                 maximumSilicateVaporCrustMassFraction * (surface.totalBasaltMassKilograms + currentSilicateVapor));

    if (currentSilicateVapor > targetSilicateVapor) {
        const double currentSilicatePartialPressure = computeSpeciesPartialPressurePascals(
            atmosphere, currentSilicateVapor, silicateVaporMolarMassKilogramsPerMole, surfaceArea,
            gravityMetersPerSecondSquared);
        workspace.condensationBasaltWeights.assign(cellCount, 0.0);
        double condensationWeightSum = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double localSaturation =
                computeSilicateSaturationVaporPressurePascals(columns.surfaceTemperatureKelvin[cellIndex]);
            const double deficit = std::max(0.0, currentSilicatePartialPressure - localSaturation);
            if (deficit > 0.0) {
                const double weight = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0) * deficit;
                workspace.condensationBasaltWeights[cellIndex] = weight;
                condensationWeightSum += weight;
            }
        }
        if (!(condensationWeightSum > 0.0)) {
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                workspace.condensationBasaltWeights[cellIndex] = grid.cellSolidAnglesSteradians[cellIndex];
            }
        }
        workspace.appliedBasaltDelta.clear();
        const double deposited = transferWeightedCrustBasaltMass(columns, currentSilicateVapor - targetSilicateVapor,
                                                                 workspace.condensationBasaltWeights, workQueue,
                                                                 &workspace.appliedBasaltDelta);
        atmosphere.atmosphericSilicateVaporMassKilograms = std::max(0.0, currentSilicateVapor - deposited);
        deltaInOut.condensedSilicateRainMassKilograms = deposited;
        deltaInOut.crustBasaltMassChanged = deposited > 0.0;
        workspace.hasSilicatePhaseChange = deposited > 0.0;
        if (deposited > 0.0) {
            workspace.localEnthalpy.assign(cellCount, 0.0);
            double totalDesiredEnthalpy = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (workspace.appliedBasaltDelta[cellIndex] > 0.0) {
                    const double energy = workspace.appliedBasaltDelta[cellIndex] *
                                          computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(
                                              std::max(columns.surfaceTemperatureKelvin[cellIndex], 10.0));
                    workspace.localEnthalpy[cellIndex] = energy;
                    totalDesiredEnthalpy += energy;
                }
            }
            const double availableVolatileEnergy =
                std::max(0.0, atmosphere.volatileAndAtmosphereInternalEnergyJoules * (1.0 - 1.0e-12));
            if (totalDesiredEnthalpy > availableVolatileEnergy && totalDesiredEnthalpy > 0.0) {
                const double scale = availableVolatileEnergy / totalDesiredEnthalpy;
                for (double& energy : workspace.localEnthalpy) {
                    energy *= scale;
                }
            }
            const double appliedEnergy =
                transferLocalColumnCrustThermalEnergy(columns, workspace.localEnthalpy, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        }
    } else if (targetSilicateVapor > currentSilicateVapor && hotVaporizingBasaltMass > 0.0) {
        const double requestedVaporization =
            std::min(targetSilicateVapor - currentSilicateVapor, hotVaporizingBasaltMass);
        workspace.appliedBasaltDelta.clear();
        const double signedDelta = transferWeightedCrustBasaltMass(
            columns, -requestedVaporization, workspace.hotVaporizeWeights, workQueue, &workspace.appliedBasaltDelta,
            workspace.hotVaporizeMaximumRemovalKilograms);
        const double actualVaporized = std::max(0.0, -signedDelta);
        atmosphere.atmosphericSilicateVaporMassKilograms += actualVaporized;
        deltaInOut.vaporizedSilicateMassKilograms = actualVaporized;
        deltaInOut.crustBasaltMassChanged = actualVaporized > 0.0;
        workspace.hasSilicatePhaseChange = actualVaporized > 0.0;
        if (actualVaporized > 0.0) {
            workspace.localEnthalpy.assign(cellCount, 0.0);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                if (workspace.appliedBasaltDelta[cellIndex] < 0.0) {
                    workspace.localEnthalpy[cellIndex] = workspace.appliedBasaltDelta[cellIndex] *
                                                         computeSilicateVaporSpecificEnthalpyJoulesPerKilogram(std::max(
                                                             columns.surfaceTemperatureKelvin[cellIndex], 10.0));
                }
            }
            const double appliedEnergy =
                transferLocalColumnCrustThermalEnergy(columns, workspace.localEnthalpy, workQueue);
            atmosphere.volatileAndAtmosphereInternalEnergyJoules -= appliedEnergy;
        }
    }
}

} // namespace derivean::simulation::columnAtmosphere::detail
