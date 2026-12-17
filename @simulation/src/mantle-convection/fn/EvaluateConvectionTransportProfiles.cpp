// Cohesive mantle convection shell mass, EOS thermal transport, silicate mantle depth, and Rayleigh-number
// permeability evaluator (~274 lines): detects true silicate mantle thickness excluding metallic core layers and
// computes Turcotte & Schubert (2014) Eqs. 6.271/6.362/6.369 global boundary-layer permeability (model prefactor
// c_u = 0.15) using convecting interior harmonic viscosity so local Darcy mobility scales strictly as eta_face^(-1)
// without soft-asthenosphere blowup.
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::mantleConvection {

void computeEnclosedRadialShellMasses(const world::MaterialFields& fields, std::vector<double>& shellMassesOut,
                                      std::vector<double>& enclosedMassBelowLayerOut) {
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    shellMassesOut.assign(radialLayerCount, 0.0);
    enclosedMassBelowLayerOut.assign(static_cast<std::size_t>(radialLayerCount) + 1U, 0.0);
    world::CompensatedSum runningEnclosedMass{};
    for (const auto& entry : world::componentsAt(fields, 0U)) {
        world::accumulate(runningEnclosedMass, entry.kilograms);
    }
    enclosedMassBelowLayerOut[0] = world::combined(runningEnclosedMass);
    for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
        world::CompensatedSum layerMassSum{};
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double cellMass = world::componentMassKilograms(world::componentsAt(fields, cellIndex));
            world::accumulate(layerMassSum, cellMass);
            world::accumulate(runningEnclosedMass, cellMass);
        }
        shellMassesOut[layerIndex] = world::combined(layerMassSum);
        enclosedMassBelowLayerOut[static_cast<std::size_t>(layerIndex) + 1U] = world::combined(runningEnclosedMass);
    }
}

CellThermalTransportProfiles computeCellThermalTransportProfiles(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue) {
    const std::size_t totalCells = states.size();
    double fallbackExpansionPerKelvin = 3.0e-5;
    double fallbackDiffusivitySquareMetersPerSecond = 1.0e-6;
    for (const auto& law : laws) {
        const auto& equation = law.equationOfState;
        if (equation.partialMeltProductComponent != 0U && equation.thermalExpansionCoefficientPerKelvin > 0.0 &&
            equation.thermalConductivityWattsPerMeterKelvin > 0.0 &&
            equation.referenceDensityKilogramsPerCubicMeter > 0.0 &&
            equation.specificHeatCapacityJoulesPerKilogramKelvin > 0.0) {
            fallbackExpansionPerKelvin = equation.thermalExpansionCoefficientPerKelvin;
            fallbackDiffusivitySquareMetersPerSecond = equation.thermalConductivityWattsPerMeterKelvin /
                                                       (equation.referenceDensityKilogramsPerCubicMeter *
                                                        equation.specificHeatCapacityJoulesPerKilogramKelvin);
            break;
        }
    }
    CellThermalTransportProfiles profiles{
        .thermalExpansionsPerKelvin = std::vector<double>(totalCells, fallbackExpansionPerKelvin),
        .thermalDiffusivitiesSquareMetersPerSecond =
            std::vector<double>(totalCells, fallbackDiffusivitySquareMetersPerSecond),
    };
    const auto computeRange = [&](std::size_t beginCell, std::size_t endCell) noexcept {
        for (std::size_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double volumeSum = 0.0;
            double expansionSum = 0.0;
            double conductivitySum = 0.0;
            double volumetricHeatCapacitySum = 0.0;
            for (const auto& phase : states[cellIndex].components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                if (equation == nullptr || !(speciesVolume > 0.0)) {
                    continue;
                }
                const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
                volumeSum += speciesVolume;
                expansionSum += speciesVolume * equation->thermalExpansionCoefficientPerKelvin;
                conductivitySum += speciesVolume * equation->thermalConductivityWattsPerMeterKelvin;
                volumetricHeatCapacitySum += speciesMass * equation->specificHeatCapacityJoulesPerKilogramKelvin;
            }
            if (volumeSum > 0.0) {
                if (expansionSum > 0.0) {
                    profiles.thermalExpansionsPerKelvin[cellIndex] = expansionSum / volumeSum;
                }
                if (conductivitySum > 0.0 && volumetricHeatCapacitySum > 0.0) {
                    profiles.thermalDiffusivitiesSquareMetersPerSecond[cellIndex] =
                        conductivitySum / volumetricHeatCapacitySum;
                }
            }
        }
    };
    constexpr std::size_t profileChunkSize = 4096U;
    if (workQueue != nullptr && totalCells >= 2U * profileChunkSize) {
        const std::size_t chunkCount = (totalCells + profileChunkSize - 1U) / profileChunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::size_t begin = chunkIndex * profileChunkSize;
            const std::size_t end = std::min(begin + profileChunkSize, totalCells);
            computeRange(begin, end);
        });
    } else {
        computeRange(0U, totalCells);
    }
    return profiles;
}

SilicateMantleDepthProfile computeSilicateMantleDepthProfile(const world::MaterialFields& fields,
                                                             std::span<const thermodynamics::ThermodynamicState> states,
                                                             std::span<const thermodynamics::ComponentLaw> laws,
                                                             const ConvectionNetwork& network,
                                                             const CellThermalTransportProfiles& thermalProfiles,
                                                             double meanSurfaceRadiusMeters) noexcept {
    SilicateMantleDepthProfile profile{};
    profile.coreMantleBoundaryRadiusMeters = fields.coreInnerRadiusMeters;
    profile.silicateMantleThicknessMeters = std::max(meanSurfaceRadiusMeters - fields.coreInnerRadiusMeters, 1.0);
    if (!fields.grid || fields.radialLayerCount == 0U) {
        return profile;
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    const std::uint32_t surfaceLayer = radialLayerCount - 1U;

    // Identify the planet's dominant mantle chemical family purely from EOS metadata in the outermost shell.
    std::uint32_t dominantMantleFamily = 0U;
    double bestSurfaceFamilyVolume = 0.0;
    for (const auto& law : laws) {
        const std::uint32_t candidateFamily = law.equationOfState.conservedChemicalFamily;
        if (candidateFamily == 0U) {
            continue;
        }
        double familyVolume = 0.0;
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t surfaceCell = world::columnCellIndex(columnIndex, surfaceLayer, radialLayerCount);
            for (const auto& phase : states[surfaceCell].components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                if (equation != nullptr && equation->conservedChemicalFamily == candidateFamily) {
                    familyVolume += phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                }
            }
        }
        if (familyVolume > bestSurfaceFamilyVolume) {
            bestSurfaceFamilyVolume = familyVolume;
            dominantMantleFamily = candidateFamily;
        }
    }

    // Find the lowest radial shell dominated by the mantle chemical family (>= 50% volume), excluding metallic core.
    std::uint32_t mantleBaseLayer = 0U;
    if (dominantMantleFamily != 0U) {
        for (std::uint32_t layerIndex = 0U; layerIndex < radialLayerCount; ++layerIndex) {
            double totalVolume = 0.0;
            double mantleFamilyVolume = 0.0;
            for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
                const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
                for (const auto& phase : states[cellIndex].components) {
                    const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                    totalVolume += speciesVolume;
                    const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                    if (equation != nullptr && equation->conservedChemicalFamily == dominantMantleFamily) {
                        mantleFamilyVolume += speciesVolume;
                    }
                }
            }
            if (totalVolume > 0.0 && mantleFamilyVolume >= 0.50 * totalVolume) {
                mantleBaseLayer = layerIndex;
                break;
            }
        }
    }

    world::CompensatedSum weightedBoundaryRadiusSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        const std::uint32_t baseCell = world::columnCellIndex(columnIndex, mantleBaseLayer, radialLayerCount);
        const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
        world::accumulate(weightedBoundaryRadiusSum, solidAngle * fields.innerRadiusMeters[baseCell]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double coreMantleBoundaryRadius =
        world::combined(solidAngleSum) > 0.0
            ? (world::combined(weightedBoundaryRadiusSum) / world::combined(solidAngleSum))
            : fields.coreInnerRadiusMeters;
    const double mantleThickness = std::max(meanSurfaceRadiusMeters - coreMantleBoundaryRadius, 1.0);

    const std::uint32_t interiorTopLayer =
        (mantleBaseLayer + 1U < radialLayerCount) ? (radialLayerCount - 2U) : mantleBaseLayer;
    world::CompensatedSum volumeSum{};
    world::CompensatedSum densitySum{};
    world::CompensatedSum gravitySum{};
    world::CompensatedSum expansionSum{};
    world::CompensatedSum diffusivitySum{};
    world::CompensatedSum inverseViscositySum{};
    for (std::uint32_t layerIndex = mantleBaseLayer; layerIndex <= interiorTopLayer; ++layerIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            const std::uint32_t cellIndex = world::columnCellIndex(columnIndex, layerIndex, radialLayerCount);
            const double cellVolume = fields.volumeCubicMeters[cellIndex];
            const double cellViscosity = network.cellCreepingViscositiesPascalSeconds[cellIndex];
            if (!(cellVolume > 0.0) || !(cellViscosity > 0.0)) {
                continue;
            }
            world::accumulate(volumeSum, cellVolume);
            world::accumulate(densitySum, cellVolume * states[cellIndex].densityKilogramsPerCubicMeter);
            world::accumulate(gravitySum, cellVolume * network.cellGravityMetersPerSecondSquared[cellIndex]);
            world::accumulate(expansionSum, cellVolume * thermalProfiles.thermalExpansionsPerKelvin[cellIndex]);
            world::accumulate(diffusivitySum,
                              cellVolume * thermalProfiles.thermalDiffusivitiesSquareMetersPerSecond[cellIndex]);
            world::accumulate(inverseViscositySum, cellVolume / cellViscosity);
        }
    }

    double temperatureContrast = defaultBoundaryLayerReferenceTemperatureContrastKelvin;
    if (mantleBaseLayer < network.shellMeanTemperaturesKelvin.size() &&
        surfaceLayer < network.shellMeanTemperaturesKelvin.size()) {
        const double acrossMantleContrast =
            network.shellMeanTemperaturesKelvin[mantleBaseLayer] - network.shellMeanTemperaturesKelvin[surfaceLayer];
        if (acrossMantleContrast > 10.0 && std::isfinite(acrossMantleContrast)) {
            temperatureContrast = acrossMantleContrast;
        }
    }

    double globalRayleighNumber = 0.0;
    const double totalInteriorVolume = world::combined(volumeSum);
    const double totalFluidityVolume = world::combined(inverseViscositySum);
    if (totalInteriorVolume > 0.0 && totalFluidityVolume > 0.0) {
        const double meanDensity = world::combined(densitySum) / totalInteriorVolume;
        const double meanGravity = world::combined(gravitySum) / totalInteriorVolume;
        const double meanExpansion = world::combined(expansionSum) / totalInteriorVolume;
        const double meanDiffusivity = world::combined(diffusivitySum) / totalInteriorVolume;
        // Volume-weighted harmonic viscosity (reciprocal of mean fluidity <1/eta>_V) represents the actively
        // convecting low-viscosity interior so stiff deep mantle cannot bias Ra downward and over-amplify hot
        // asthenospheric faces, while every face still keeps strict eta_face^(-1) scaling across stiff LAB/CMB walls.
        const double effectiveConvectingViscosityPascalSeconds = totalInteriorVolume / totalFluidityVolume;
        if (meanDensity > 0.0 && meanGravity > 0.0 && meanExpansion > 0.0 && meanDiffusivity > 0.0 &&
            effectiveConvectingViscosityPascalSeconds > 0.0) {
            globalRayleighNumber = (meanDensity * meanGravity * meanExpansion * temperatureContrast * mantleThickness *
                                    mantleThickness * mantleThickness) /
                                   (meanDiffusivity * effectiveConvectingViscosityPascalSeconds);
        }
    }

    profile.mantleBaseLayerIndex = mantleBaseLayer;
    profile.coreMantleBoundaryRadiusMeters = coreMantleBoundaryRadius;
    profile.silicateMantleThicknessMeters = mantleThickness;
    profile.mantleTemperatureContrastKelvin = temperatureContrast;
    profile.globalMantleRayleighNumber =
        std::isfinite(globalRayleighNumber) ? std::max(globalRayleighNumber, 0.0) : 0.0;
    return profile;
}

double computeGlobalMantlePermeabilityScaleSquareMeters(double maximumPlumeDiameterMeters,
                                                        double silicateMantleThicknessMeters,
                                                        double globalMantleRayleighNumber,
                                                        double stokesDragCoefficient) noexcept {
    const double maximumPermeabilityScaleSquareMeters =
        (maximumPlumeDiameterMeters * maximumPlumeDiameterMeters) / stokesDragCoefficient;
    if (globalMantleRayleighNumber > criticalRayleighNumberRigidBoundaries && silicateMantleThicknessMeters > 0.0) {
        // Turcotte & Schubert (2014) Ch. 6 Eqs. 6.362, 6.369 boundary-layer velocity scaling with effective model
        // prefactor c_u = 0.15 for whole-mantle spherical-shell Darcy projection: u_0 = c_u * (kappa / D) * Ra^(2/3).
        // Matching Darcy velocity v ~ (K_global / eta_eff) * (rho * g * alpha * Delta_T) = K_global * (kappa / D^3) *
        // Ra gives K_global = c_u * D^2 * Ra^(-1/3), keeping local face mobility strictly proportional to
        // eta_face^(-1).
        const double boundaryLayerPermeabilityScaleSquareMeters =
            (boundaryLayerConvectionVelocityPrefactor * silicateMantleThicknessMeters * silicateMantleThicknessMeters) /
            std::cbrt(globalMantleRayleighNumber);
        return std::min(maximumPermeabilityScaleSquareMeters, boundaryLayerPermeabilityScaleSquareMeters);
    }
    return maximumPermeabilityScaleSquareMeters;
}

} // namespace derivean::simulation::mantleConvection
