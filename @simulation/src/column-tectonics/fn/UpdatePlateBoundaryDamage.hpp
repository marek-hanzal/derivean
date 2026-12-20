#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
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

    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidFraction =
                    1.0 - columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
                const double brittleThickness = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[cellIndex], columns.surfaceTemperatureKelvin[cellIndex],
                    columns.mantleTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex]);
                if (solidFraction <= 0.25 || brittleThickness <= 1.0) {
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
                const double driveRate = peakPlasticSlipSpeedMetersPerSecond / damageLocalizationSlipLengthMeters;

                const double mantleTemperature = columns.mantleTemperatureKelvin[cellIndex];
                const double shearZoneRootTemperature =
                    std::min(mantleTemperature, columnFracture::referenceDamageHealingTemperatureKelvin +
                                                    0.15 * std::max(0.0, mantleTemperature - 1550.0));
                const double thermalHealSeconds =
                    columnFracture::computeDamageHealingTimescaleSeconds(shearZoneRootTemperature, currentDamage);
                const double thermalHealRate = 1.0 / std::max(thermalHealSeconds, 1.0);

                // Cold depleted cratonic interiors suture inactive scars over ~60 Myr once deformation ceases
                // (Lenardic, Moresi & Muhlhaus 2003), without fighting actively rifting boundaries.
                const double keelThickness = columns.cratonicKeelThicknessMeters[cellIndex];
                const double keelFraction = keelThickness / (keelThickness + cratonicSutureKeelScaleMeters);
                const double activitySuppression = 1.0 / (1.0 + driveRate * cratonicSutureHealingTimescaleSeconds);
                const double cratonSutureRate =
                    (keelFraction * keelFraction * activitySuppression) / cratonicSutureHealingTimescaleSeconds;

                const double healRate = thermalHealRate + cratonSutureRate;
                const double totalRate = driveRate + healRate;
                if (totalRate > 0.0) {
                    const double equilibriumDamage = (driveRate * columnFracture::maximumDamageValue) / totalRate;
                    const double updatedDamage = equilibriumDamage + (currentDamage - equilibriumDamage) *
                                                                         std::exp(-totalRate * durationSeconds);
                    columns.brittleDamage[cellIndex] =
                        std::clamp(updatedDamage, 0.0, columnFracture::maximumDamageValue);
                }
            }
        });
}

} // namespace derivean::simulation::columnTectonics
