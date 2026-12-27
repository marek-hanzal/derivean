#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnTectonics {

// Strictly dt-invariant and mesh-resolution-independent analytical exponential ODE evolving cell-centered advected
// plastic strain-weakening damage columns.brittleDamage (Lavier et al. 2000; Tackley 2000; Bercovici & Ricard 2014):
//   dD/dt = (v_slip_plastic / L_weak) * (D_max - D) - (r_thermal(T, D) + r_craton(H_keel)) * D
// where v_slip_plastic = eps_dot_plastic * d_e cancels mesh edge spacing d_e identically across L4..L7.
inline void updateAdvectedPlateDamage(planetColumns::PlanetColumns& columns,
                                      std::span<const double> edgePlasticStrainRatePerSecond, double durationSeconds,
                                      core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || !(durationSeconds > 0.0)) {
        return;
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidFraction =
                    1.0 - rheology::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
                const double solidRamp = std::clamp((solidFraction - 0.15) / 0.20, 0.0, 1.0);
                const double solidDamageGate = solidRamp * solidRamp * (3.0 - 2.0 * solidRamp);
                const double brittleThickness = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[cellIndex], columns.surfaceTemperatureKelvin[cellIndex],
                    columns.mantleTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex]);
                if (solidDamageGate <= 0.0 || brittleThickness <= 1.0) {
                    columns.brittleDamage[cellIndex] = 0.0;
                    continue;
                }

                double peakPlasticSlipSpeedMetersPerSecond = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double slipSpeed =
                        edgePlasticStrainRatePerSecond[edgeIndex] * grid.edges[edgeIndex].centerDistanceMeters;
                    peakPlasticSlipSpeedMetersPerSecond = std::max(peakPlasticSlipSpeedMetersPerSecond, slipSpeed);
                }

                const double currentDamage =
                    std::clamp(columns.brittleDamage[cellIndex], 0.0, columnFracture::maximumDamageValue);
                const double driveRate =
                    solidDamageGate * (peakPlasticSlipSpeedMetersPerSecond / damageLocalizationSlipLengthMeters);
                if (currentDamage == 0.0 && driveRate == 0.0) {
                    columns.brittleDamage[cellIndex] = 0.0;
                    continue;
                }

                const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
                const auto lithosphereGeometry =
                    planetColumns::computeColumnLithosphereGeometry(columns, static_cast<std::uint32_t>(cellIndex));
                const double keelThickness = lithosphereGeometry.effectiveSubMohoKeelThicknessMeters;
                // Shallow hot asthenosphere strictly beneath thin young mid-ocean ridges (unified thermal lid
                // H_L < 24 km) elevates the brittle root temperature so freshly accreted seafloor anneals into rigid
                // oceanic plates, while intact early oceans (>= 24 km), mature slabs, and continental sutures keep
                // exact zero boost. Baseline brittle root temperature tracks the conductive mid-lithosphere geotherm
                // 0.5 * (T_surf + T_m) (~944 K on modern Earth 288 K / 1600 K), so hot 735 K Venusian crusts anneal
                // rapidly (~0.2 Myr) while cold 100 K cryogenic crusts preserve ancient fractures over geological
                // timescales.
                const double thermalLidMeters = lithosphereGeometry.thermalLithosphereThicknessMeters;
                const double hotRidgeFraction =
                    std::clamp((hotRidgeAnnealingThermalLidCutoffMeters - thermalLidMeters) /
                                   hotRidgeAnnealingThermalLidTransitionWidthMeters,
                               0.0, 1.0);
                const double hotRidgeWeight = hotRidgeFraction * hotRidgeFraction * (3.0 - 2.0 * hotRidgeFraction);
                const double clampedSurfaceTemperature =
                    std::clamp(columns.surfaceTemperatureKelvin[cellIndex], 50.0, mantleTemperature);
                const double baselineRootTemperature =
                    clampedSurfaceTemperature + 0.50 * std::max(0.0, mantleTemperature - clampedSurfaceTemperature);
                const double shearZoneRootTemperature =
                    std::min(mantleTemperature,
                             baselineRootTemperature + hotRidgeAnnealingRootTemperatureWeight * hotRidgeWeight *
                                                           std::max(0.0, mantleTemperature - baselineRootTemperature));
                // Hoist the temperature-only Arrhenius base healing timescale outside the substep loop (exact match
                // with computeDamageHealingTimescaleSeconds, eliminating 2*N exp() calls per damaged cell).
                const double baseThermalHealSeconds =
                    columnFracture::computeDamageHealingTimescaleSeconds(shearZoneRootTemperature, 0.0);
                // Integrate the nonlinear Zener-pinned damage ODE with 2nd-order exponential midpoint substeps
                // (<= 0.5 Myr per substep) so D stays strictly bounded in [0, D_max] while eliminating frozen-healing
                // timestep splitting bias between 1 Myr, 5 Myr, and 15 Myr intervals.
                constexpr double maximumDamageIntegrationSubstepSeconds = 0.5e6 * chronology::secondsPerJulianYear;
                const std::uint32_t damageSubsteps = static_cast<std::uint32_t>(
                    std::clamp(std::ceil(durationSeconds / maximumDamageIntegrationSubstepSeconds), 1.0, 64.0));
                const double damageSubstepDuration = durationSeconds / static_cast<double>(damageSubsteps);

                // Cold depleted cratonic interiors suture inactive scars slowly over ~300 Myr once deformation ceases
                // (Buiter & Torsvik 2014; Bercovici & Ricard 2014; Lenardic, Moresi & Muhlhaus 2003), preserving
                // collisional sutures as Wilson-cycle breakup seams without fighting actively rifting boundaries.
                const double keelFraction = keelThickness / (keelThickness + cratonicSutureKeelScaleMeters);
                const double activitySuppression = 1.0 / (1.0 + driveRate * cratonicSutureHealingTimescaleSeconds);
                const double cratonSutureRate =
                    (keelFraction * keelFraction * activitySuppression) / cratonicSutureHealingTimescaleSeconds;
                const double partialMeltAnnealingRate =
                    (1.0 - solidDamageGate) / planetColumns::moltenLithosphereErosionTimescaleSeconds;

                const auto evaluateThermalHealSeconds = [&](double damageValue) noexcept -> double {
                    const double clampedDamage = std::clamp(damageValue, 0.0, 1.0);
                    const double pinningFactor =
                        1.0 - columnFracture::zenerPinningCoefficient * clampedDamage * clampedDamage * clampedDamage;
                    return baseThermalHealSeconds / std::max(pinningFactor * pinningFactor, 1.0e-4);
                };

                const auto advanceExponentialDamage = [](double startingDamage, double drive, double heal,
                                                         double stepDuration) noexcept -> double {
                    const double totalRate = drive + heal;
                    if (!(totalRate > 0.0)) {
                        return startingDamage;
                    }
                    const double equilibriumDamage = (drive * columnFracture::maximumDamageValue) / totalRate;
                    return std::clamp(equilibriumDamage +
                                          (startingDamage - equilibriumDamage) * std::exp(-totalRate * stepDuration),
                                      0.0, columnFracture::maximumDamageValue);
                };

                double integratedDamage = currentDamage;
                for (std::uint32_t substep = 0U; substep < damageSubsteps; ++substep) {
                    const double startThermalHealSeconds = evaluateThermalHealSeconds(integratedDamage);
                    const double startHealRate =
                        (1.0 / std::max(startThermalHealSeconds, 1.0)) + cratonSutureRate + partialMeltAnnealingRate;
                    const double midpointDamage = advanceExponentialDamage(integratedDamage, driveRate, startHealRate,
                                                                           0.5 * damageSubstepDuration);
                    const double midpointThermalHealSeconds = evaluateThermalHealSeconds(midpointDamage);
                    const double midpointHealRate =
                        (1.0 / std::max(midpointThermalHealSeconds, 1.0)) + cratonSutureRate + partialMeltAnnealingRate;
                    integratedDamage =
                        advanceExponentialDamage(integratedDamage, driveRate, midpointHealRate, damageSubstepDuration);
                }
                columns.brittleDamage[cellIndex] = integratedDamage;
            }
        });
}

} // namespace derivean::simulation::columnTectonics
