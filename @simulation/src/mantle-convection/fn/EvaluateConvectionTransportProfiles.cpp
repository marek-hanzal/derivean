// Cohesive mantle convection shell mass, EOS thermal transport, silicate mantle/core depth, and Rayleigh-number
// permeability evaluator (330 lines): evaluates Anderson-Gruneisen high-pressure EOS thermal expansivity alpha_EOS(P),
// detects true silicate mantle thickness excluding metallic core layers, and computes isolated domain Rayleigh numbers
// and Turcotte & Schubert (2014) Eqs. 6.271/6.362/6.369 boundary-layer permeability (model prefactor c_u = 0.15) using
// convecting interior harmonic viscosity so silicate Ra_mantle never leaks into metallic core cells.
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::mantleConvection {
namespace {

// Evaluates volume-weighted domain Rayleigh number using harmonic convecting viscosity (reciprocal of mean fluidity
// <1/eta>_V) over the selected radial layer range so silicate mantle and metallic core convection domains remain
// strictly isolated.
[[nodiscard]] double computeDomainRayleighNumber(const world::MaterialFields& fields,
                                                 std::span<const thermodynamics::ThermodynamicState> states,
                                                 const ConvectionNetwork& network,
                                                 const CellThermalTransportProfiles& thermalProfiles,
                                                 bool includeCentralCoreCell, std::uint32_t firstLayerIndex,
                                                 std::uint32_t lastLayerIndexInclusive, double domainThicknessMeters,
                                                 double temperatureContrastKelvin) noexcept {
    if (!(domainThicknessMeters > 0.0) || !(temperatureContrastKelvin > 0.0) || !fields.grid) {
        return 0.0;
    }
    const std::uint32_t columnCount = fields.grid->totalCellCount;
    const std::uint32_t radialLayerCount = fields.radialLayerCount;
    world::CompensatedSum volumeSum{};
    world::CompensatedSum densitySum{};
    world::CompensatedSum gravitySum{};
    world::CompensatedSum expansionSum{};
    world::CompensatedSum diffusivitySum{};
    world::CompensatedSum inverseViscositySum{};

    const auto accumulateCell = [&](std::size_t cellIndex) noexcept {
        const double cellVolume = fields.volumeCubicMeters[cellIndex];
        const double cellViscosity = network.cellCreepingViscositiesPascalSeconds[cellIndex];
        if (!(cellVolume > 0.0) || !(cellViscosity > 0.0)) {
            return;
        }
        world::accumulate(volumeSum, cellVolume);
        world::accumulate(densitySum, cellVolume * states[cellIndex].densityKilogramsPerCubicMeter);
        world::accumulate(gravitySum, cellVolume * network.cellGravityMetersPerSecondSquared[cellIndex]);
        world::accumulate(expansionSum, cellVolume * thermalProfiles.thermalExpansionsPerKelvin[cellIndex]);
        world::accumulate(diffusivitySum,
                          cellVolume * thermalProfiles.thermalDiffusivitiesSquareMetersPerSecond[cellIndex]);
        world::accumulate(inverseViscositySum, cellVolume / cellViscosity);
    };

    if (includeCentralCoreCell && !states.empty()) {
        accumulateCell(0U);
    }
    for (std::uint32_t layerIndex = firstLayerIndex; layerIndex <= lastLayerIndexInclusive; ++layerIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            accumulateCell(world::columnCellIndex(columnIndex, layerIndex, radialLayerCount));
        }
    }

    const double totalVolume = world::combined(volumeSum);
    const double totalFluidityVolume = world::combined(inverseViscositySum);
    if (!(totalVolume > 0.0) || !(totalFluidityVolume > 0.0)) {
        return 0.0;
    }
    const double meanDensity = world::combined(densitySum) / totalVolume;
    const double meanGravity = world::combined(gravitySum) / totalVolume;
    const double meanExpansion = world::combined(expansionSum) / totalVolume;
    const double meanDiffusivity = world::combined(diffusivitySum) / totalVolume;
    const double effectiveConvectingViscosityPascalSeconds = totalVolume / totalFluidityVolume;
    if (!(meanDensity > 0.0) || !(meanGravity > 0.0) || !(meanExpansion > 0.0) || !(meanDiffusivity > 0.0) ||
        !(effectiveConvectingViscosityPascalSeconds > 0.0)) {
        return 0.0;
    }
    const double rayleighNumber = (meanDensity * meanGravity * meanExpansion * temperatureContrastKelvin *
                                   domainThicknessMeters * domainThicknessMeters * domainThicknessMeters) /
                                  (meanDiffusivity * effectiveConvectingViscosityPascalSeconds);
    return std::isfinite(rayleighNumber) ? std::max(rayleighNumber, 0.0) : 0.0;
}

} // namespace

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
            const double clampedPressurePascals = std::max(0.0, states[cellIndex].pressurePascals);
            for (const auto& phase : states[cellIndex].components) {
                const auto* equation = thermodynamics::findMaterialEquationOfState(laws, phase.component);
                const double speciesVolume = phase.solidVolumeCubicMeters + phase.liquidVolumeCubicMeters;
                if (equation == nullptr || !(speciesVolume > 0.0)) {
                    continue;
                }
                const double speciesMass = phase.solidMassKilograms + phase.liquidMassKilograms;
                volumeSum += speciesVolume;
                // Exact Anderson-Gruneisen high-pressure EOS thermal expansivity:
                //   V_species * alpha_EOS(P, T) = m_species * (dv/dT)_P = m_species * (alpha_0 / rho_0) * c(P)^2.
                if (speciesMass > 0.0) {
                    expansionSum +=
                        speciesMass * thermodynamics::specificVolumeTemperatureDerivativeCubicMetersPerKilogramKelvin(
                                          *equation, clampedPressurePascals);
                } else {
                    expansionSum += speciesVolume * equation->thermalExpansionCoefficientPerKelvin *
                                    thermodynamics::thermalExpansionPressureFactor(*equation, clampedPressurePascals);
                }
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

    double temperatureContrast = defaultBoundaryLayerReferenceTemperatureContrastKelvin;
    if (mantleBaseLayer < network.shellMeanTemperaturesKelvin.size() &&
        surfaceLayer < network.shellMeanTemperaturesKelvin.size()) {
        const double acrossMantleContrast =
            network.shellMeanTemperaturesKelvin[mantleBaseLayer] - network.shellMeanTemperaturesKelvin[surfaceLayer];
        if (acrossMantleContrast > 10.0 && std::isfinite(acrossMantleContrast)) {
            temperatureContrast = acrossMantleContrast;
        }
    }

    const double globalRayleighNumber =
        computeDomainRayleighNumber(fields, states, network, thermalProfiles, false, mantleBaseLayer, interiorTopLayer,
                                    mantleThickness, temperatureContrast);

    double coreRayleighNumber = 0.0;
    if (mantleBaseLayer > 0U && (mantleBaseLayer - 1U) < network.shellMeanTemperaturesKelvin.size()) {
        double coreTemperatureContrast = defaultBoundaryLayerReferenceTemperatureContrastKelvin;
        const double acrossCoreContrast =
            states[0].temperatureKelvin - network.shellMeanTemperaturesKelvin[mantleBaseLayer - 1U];
        if (acrossCoreContrast > 10.0 && std::isfinite(acrossCoreContrast)) {
            coreTemperatureContrast = acrossCoreContrast;
        }
        coreRayleighNumber =
            computeDomainRayleighNumber(fields, states, network, thermalProfiles, true, 0U, mantleBaseLayer - 1U,
                                        std::max(coreMantleBoundaryRadius, 1.0), coreTemperatureContrast);
    }

    profile.mantleBaseLayerIndex = mantleBaseLayer;
    profile.coreMantleBoundaryRadiusMeters = coreMantleBoundaryRadius;
    profile.silicateMantleThicknessMeters = mantleThickness;
    profile.mantleTemperatureContrastKelvin = temperatureContrast;
    profile.globalMantleRayleighNumber = globalRayleighNumber;
    profile.coreRayleighNumber = coreRayleighNumber;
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
