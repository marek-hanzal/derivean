#include "crustal-surface/fn/UpdatePlateDamage.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

// Physical convective remelting timescale [s] for erasing brittle damage in a super-percolation magma ocean
// (fluidMobility > 0.5; Costa et al. 2009), keeping solid conductive lids over deep partial melt intact.
constexpr double magmaOceanDamageAnnealingTimescaleSeconds = 1.0e4 * chronology::secondsPerJulianYear;
// Bažant & Oh (1983) crack-band theory / Lavier, Buck & Poliakov (2000) finite-slip fault localization:
// a lithospheric shear band has finite physical width w_0 (~120 km, comparable to flexural wavelength and ~2x
// lithospheric thickness); on a Voronoi mesh of cell spacing h, the numerically resolved shear-zone width adds in
// quadrature w_eff(h) = sqrt(w_0^2 + h^2). Scaling the effective strain threshold by min(1, w_eff(h_ref) / w_eff(h))
// keeps Earth-scale L=7 (~56 km cell) exact at 1.0 while adjusting coarse L=5 (~224 km cell, ~0.521x) to match its
// resolved shear-zone width without over-damaging smooth early planetary deformation.
constexpr double physicalFaultZoneWidthMeters = 120000.0;
constexpr double referenceFaultZoneCellSpacingMeters = 56000.0;

} // namespace

void updatePlateDamageAndMetrics(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                 const ThinShellCellInputs& inputs, const ThinShellAssembledSystem& system,
                                 std::span<const double> velocityEastNorthInterleaved, double durationSeconds,
                                 const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut,
                                 PlateMotionSolveSummary& summaryInOut, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto& topology = system.topology ? *system.topology : *acquireThinShellMeshTopology(surfaceGrid);
    double meshWidthScale = 1.0;
    if (stateInOut.planetRadiusMeters > 0.0 && cellCount > 0U) {
        const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
        const double cellSpacingMeters =
            planetRadiusMeters * std::sqrt((4.0 * std::numbers::pi) / static_cast<double>(cellCount));
        const double referenceEffectiveWidthMeters =
            std::hypot(physicalFaultZoneWidthMeters, referenceFaultZoneCellSpacingMeters);
        const double resolvedEffectiveWidthMeters = std::hypot(physicalFaultZoneWidthMeters, cellSpacingMeters);
        meshWidthScale = std::min(1.0, referenceEffectiveWidthMeters / std::max(resolvedEffectiveWidthMeters, 1.0));
    }
    const double baseDamageStrainScale = std::max(configuration.damageAccumulationStrainScale, 1.0e-6);
    const double damageStrainScale = std::max(baseDamageStrainScale * meshWidthScale, 1.0e-6);
    const double referenceHealTimescale = std::max(configuration.damageHealingReferenceTimescaleSeconds, 1.0);
    const double inverseReferenceHealTemperature =
        1.0 / std::max(configuration.damageHealingReferenceTemperatureKelvin, 1.0);
    const double healingActivationOverGas =
        configuration.damageHealingActivationEnergyJoulesPerMole / material::universalGasConstantJoulesPerMoleKelvin;

    constexpr std::uint32_t damageChunkSize = 2048U;
    const std::size_t damageChunkCount = (static_cast<std::size_t>(cellCount) + damageChunkSize - 1U) / damageChunkSize;
    std::vector<double> chunkMaximumSpeeds(damageChunkCount, 0.0);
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

            const std::uint8_t triangleCount = topology.cellIncidentTriangleCounts[cellIndex];
            const bool hasDamageYieldActivities =
                system.triangleDamageYieldActivities.size() == system.triangleStrainRateInvariantsPerSecond.size();
            double strainRateSum = 0.0;
            double plasticWorkRateSum = 0.0;
            for (std::uint8_t slot = 0U; slot < triangleCount; ++slot) {
                const std::uint32_t triangleIndex = topology.cellIncidentTriangles[cellIndex][slot];
                const double invariant = system.triangleStrainRateInvariantsPerSecond[triangleIndex];
                const double yieldActivity = hasDamageYieldActivities
                                                 ? system.triangleDamageYieldActivities[triangleIndex]
                                                 : system.trianglePlasticYieldFractions[triangleIndex];
                strainRateSum += invariant;
                plasticWorkRateSum += yieldActivity * yieldActivity * yieldActivity * invariant;
            }
            const double inverseCount = triangleCount > 0U ? (1.0 / static_cast<double>(triangleCount)) : 0.0;
            const double cellStrainRate = strainRateSum * inverseCount;
            const double cellPlasticWorkRate = plasticWorkRateSum * inverseCount;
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
            const double healingRate = solidHealingRate + moltenAnnealingRate;
            const double productionRate = brittleDamageProductionFactor * (cellPlasticWorkRate / damageStrainScale);
            const double totalRate = productionRate + healingRate;

            const double oldDamage = std::clamp(static_cast<double>(stateInOut.plasticDamage[cellIndex]), 0.0, 1.0);
            double updatedDamage = oldDamage;
            if (totalRate > 0.0 && durationSeconds > 0.0) {
                const double equilibriumDamage = productionRate / totalRate;
                const double decayFactor = std::exp(-std::min(totalRate * durationSeconds, 60.0));
                updatedDamage = equilibriumDamage + (oldDamage - equilibriumDamage) * decayFactor;
            }
            stateInOut.plasticDamage[cellIndex] = static_cast<float>(std::clamp(updatedDamage, 0.0, 1.0));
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
