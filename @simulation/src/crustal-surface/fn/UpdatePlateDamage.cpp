#include "crustal-surface/fn/UpdatePlateDamage.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

// Physical convective remelting timescale [s] for erasing brittle damage in a super-percolation magma ocean
// (fluidMobility > 0.5; Costa et al. 2009), keeping solid conductive lids over deep partial melt intact.
constexpr double magmaOceanDamageAnnealingTimescaleSeconds = 1.0e4 * chronology::secondsPerJulianYear;

} // namespace

void updatePlateDamageAndMetrics(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                 const ThinShellCellInputs& inputs, const ThinShellAssembledSystem& system,
                                 std::span<const double> velocityEastNorthInterleaved, double durationSeconds,
                                 const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut,
                                 PlateMotionSolveSummary& summaryInOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto& topology = system.topology ? *system.topology : *acquireThinShellMeshTopology(surfaceGrid);
    const double damageStrainScale = std::max(configuration.damageAccumulationStrainScale, 1.0e-6);
    const double maximumViscosityRatio = std::max(configuration.maximumLithosphereToAsthenosphereViscosityRatio, 1.0);
    const double yieldStrengthScale = std::clamp(configuration.lithosphericYieldStrengthScaleFactor, 1.0e-3, 1.0);
    const double referenceHealTimescale = std::max(configuration.damageHealingReferenceTimescaleSeconds, 1.0);
    const double inverseReferenceHealTemperature =
        1.0 / std::max(configuration.damageHealingReferenceTemperatureKelvin, 1.0);
    const double healingActivationOverGas =
        configuration.damageHealingActivationEnergyJoulesPerMole / material::universalGasConstantJoulesPerMoleKelvin;
    const double zenerPinningStrength = std::clamp(configuration.damageZenerPinningStrength, 0.0, 0.95);
    const auto zenerPinningFactor = [zenerPinningStrength](double damage) noexcept {
        const double pinned = 1.0 - zenerPinningStrength * damage * damage * damage;
        return pinned * pinned;
    };

    constexpr std::uint32_t damageChunkSize = 2048U;
    const std::size_t damageChunkCount = (static_cast<std::size_t>(cellCount) + damageChunkSize - 1U) / damageChunkSize;
    std::vector<double> chunkMaximumSpeeds(damageChunkCount, 0.0);
    const bool hasIntactCreepViscosities = inputs.intactCreepViscosityPascalSeconds.size() == cellCount;
    const bool hasAsthenosphereViscosities = inputs.asthenosphereViscosityPascalSeconds.size() == cellCount;
    const bool hasIntactYieldStresses = inputs.intactYieldStressPascals.size() == cellCount;
    const auto updateDamageChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * damageChunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + damageChunkSize, cellCount));
        double localMaximumSpeed = 0.0;
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double velocityEast = velocityEastNorthInterleaved[2U * cellIndex];
            const double velocityNorth = velocityEastNorthInterleaved[2U * cellIndex + 1U];
            stateInOut.plateVelocityEastMetersPerSecond[cellIndex] = static_cast<float>(velocityEast);
            stateInOut.plateVelocityNorthMetersPerSecond[cellIndex] = static_cast<float>(velocityNorth);
            localMaximumSpeed = std::max(localMaximumSpeed, std::hypot(velocityEast, velocityNorth));

            const double safeAsthenosphereViscosity =
                hasAsthenosphereViscosities ? std::max(inputs.asthenosphereViscosityPascalSeconds[cellIndex], 1.0)
                                            : 1.0;
            const double boundedIntactCreepViscosity =
                hasIntactCreepViscosities
                    ? std::clamp(inputs.intactCreepViscosityPascalSeconds[cellIndex], safeAsthenosphereViscosity,
                                 maximumViscosityRatio * safeAsthenosphereViscosity)
                    : safeAsthenosphereViscosity;
            const double intactYieldStress =
                hasIntactYieldStresses
                    ? std::max(inputs.intactYieldStressPascals[cellIndex] * yieldStrengthScale, 1.0e4)
                    : 1.0e4;

            const std::uint8_t triangleCount = topology.cellIncidentTriangleCounts[cellIndex];
            double strainRateSum = 0.0;
            double damageWorkRateSum = 0.0;
            for (std::uint8_t slot = 0U; slot < triangleCount; ++slot) {
                const std::uint32_t triangleIndex = topology.cellIncidentTriangles[cellIndex][slot];
                const double invariant = system.triangleStrainRateInvariantsPerSecond[triangleIndex];
                strainRateSum += invariant;
                // Bercovici & Ricard (2012 PEPI Eq. 40; 2014 Nature): intact-envelope visco-plastic driving-stress
                // work rate vanishes quadratically (~ eps_dot^2) in quiet rigid plate interiors while preventing
                // post-localization viscosity collapse from extinguishing active mylonitic boundaries as D -> 1.
                const double intactViscousStress = 2.0 * boundedIntactCreepViscosity * invariant;
                const double damageDrivingStress =
                    intactViscousStress / (1.0 + intactViscousStress / intactYieldStress);
                damageWorkRateSum += damageDrivingStress * invariant;
            }
            const double inverseCount = triangleCount > 0U ? (1.0 / static_cast<double>(triangleCount)) : 0.0;
            const double cellStrainRate = strainRateSum * inverseCount;
            const double cellDamageWorkRate = damageWorkRateSum * inverseCount;
            stateInOut.strainRateInvariantPerSecond[cellIndex] = static_cast<float>(cellStrainRate);

            const double fluidMobility = std::clamp(inputs.fluidMobilityFactors[cellIndex], 0.0, 1.0);
            // Coherent brittle microcracking requires locked solid rock (Costa et al. 2009; Bercovici & Ricard 2014):
            // smoothly suppress brittle damage production across partially molten crystal-melt mush (fluidMobility in
            // [0.10, 0.40]) and ramp mush/magma annealing once fluidMobility exceeds 0.15 so newly frozen crust starts
            // intact without locked-in freezing damage.
            const double solidBrittleCoherence = std::clamp((0.40 - fluidMobility) / 0.30, 0.0, 1.0);
            const double brittleDamageProductionFactor =
                solidBrittleCoherence * solidBrittleCoherence * (3.0 - 2.0 * solidBrittleCoherence);
            const double mushAnnealingFraction = std::clamp((fluidMobility - 0.15) / 0.85, 0.0, 1.0);
            const double midTemperature = std::clamp(inputs.midLithosphereTemperatureKelvin[cellIndex], 200.0, 4000.0);
            const double arrheniusExponent = std::clamp(
                healingActivationOverGas * (1.0 / midTemperature - inverseReferenceHealTemperature), -12.0, 12.0);
            const double solidHealingRate = std::exp(-arrheniusExponent) / referenceHealTimescale;
            const double moltenAnnealingRate =
                (mushAnnealingFraction * mushAnnealingFraction) / magmaOceanDamageAnnealingTimescaleSeconds;
            const double characteristicDamageWorkDensity = intactYieldStress * damageStrainScale;
            const double productionRate =
                brittleDamageProductionFactor * (cellDamageWorkRate / characteristicDamageWorkDensity);
            const double oldDamage = std::clamp(static_cast<double>(stateInOut.plasticDamage[cellIndex]), 0.0, 1.0);

            // Bercovici & Ricard (2012, 2014) secondary-phase Zener-pinned grain-growth healing:
            // integrate dD/dt = P * (1 - D) - (H_solid * Z(D) + H_molten) * D via a 2-stage midpoint exact
            // exponential update (unconditionally bounded in [0, 1] and bitwise deterministic across thread counts).
            const auto advanceDamageExponential = [&](double zenerFactor, double stepDurationSeconds) noexcept {
                const double healingRate = solidHealingRate * zenerFactor + moltenAnnealingRate;
                const double totalRate = productionRate + healingRate;
                if (!(totalRate > 0.0) || !(stepDurationSeconds > 0.0)) {
                    return oldDamage;
                }
                const double equilibriumDamage = productionRate / totalRate;
                const double decayFactor = std::exp(-std::min(totalRate * stepDurationSeconds, 60.0));
                return std::clamp(equilibriumDamage + (oldDamage - equilibriumDamage) * decayFactor, 0.0, 1.0);
            };
            double updatedDamage = oldDamage;
            if (durationSeconds > 0.0 &&
                (productionRate > 0.0 || solidHealingRate > 0.0 || moltenAnnealingRate > 0.0)) {
                const double midpointDamage =
                    advanceDamageExponential(zenerPinningFactor(oldDamage), 0.5 * durationSeconds);
                updatedDamage = advanceDamageExponential(zenerPinningFactor(midpointDamage), durationSeconds);
            }
            stateInOut.plasticDamage[cellIndex] = static_cast<float>(updatedDamage);
        }
        chunkMaximumSpeeds[chunkIndex] = localMaximumSpeed;
    };

    if (workQueue != nullptr && damageChunkCount >= 2U) {
        workQueue->runBatch(damageChunkCount, updateDamageChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < damageChunkCount; ++chunkIndex) {
            updateDamageChunk(chunkIndex);
        }
    }

    double maximumPlateSpeed = 0.0;
    for (double speed : chunkMaximumSpeeds) {
        maximumPlateSpeed = std::max(maximumPlateSpeed, speed);
    }
    computePlatenessMetrics(surfaceGrid, stateInOut.strainRateInvariantPerSecond, summaryInOut.platenessMetric,
                            summaryInOut.rigidInteriorAreaFraction);
    summaryInOut.maximumPlateSpeedMetersPerSecond = maximumPlateSpeed;
    stateInOut.platenessMetric = summaryInOut.platenessMetric;
    stateInOut.rigidInteriorAreaFraction = summaryInOut.rigidInteriorAreaFraction;
}

} // namespace derivean::simulation::crustalSurface
