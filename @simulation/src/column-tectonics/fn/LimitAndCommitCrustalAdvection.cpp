#include "column-tectonics/fn/CrustalAdvectionStages.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

void commitCrustalAdvectionSubstep(planetColumns::PlanetColumns& columns,
                                   const CrustalAdvectionSubstepFlags& substepFlags,
                                   std::uint8_t globalActiveLithologyMask, std::size_t cellChunkSize,
                                   const CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* snapshotsPointer = workspace.cellSnapshots.data();
    const auto* lithologySnapshotsPointer = workspace.cellLithologySnapshots.data();
    const bool hasAnySurfaceIron = substepFlags.hasAnySurfaceIron;
    const bool hasSedimentOrCarbonate =
        (globalActiveLithologyMask & (lithologyCoarseFineBit | lithologyCarbonateBit)) != 0U;

    // Fused Cell Pass 4: Evaluate exact canonical first->second advection & spreading transfers on the fly from
    // immutable Pass-2/3 state (strict bit-for-bit antisymmetry & machine-precision conservation) and commit.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const auto& selfSnapshot = snapshotsPointer[columnIndex];
                const double oldCrustMass = columns.basaltMassKilograms[columnIndex] +
                                            columns.felsicMassKilograms[columnIndex] +
                                            (hasAnySurfaceIron ? columns.surfaceIronMassKilograms[columnIndex] : 0.0);
                const double oldAgeMass = oldCrustMass * selfSnapshot.crustAgeSeconds;
                const double oldRelaxedMass = columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] /
                                              selfSnapshot.inverseAreaPerSquareMeter;
                const double oldLithificationSediment =
                    (hasSedimentOrCarbonate && (selfSnapshot.activeLithologyMask != 0U))
                        ? (planetColumns::computeColumnSedimentMassKilograms(columns, columnIndex) *
                           lithologySnapshotsPointer[columnIndex].sedimentLithificationFraction)
                        : 0.0;

                const CellAdvectionTransferTotals totals = gatherCellCrustalAdvectionTransfers(
                    grid, columnIndex, workspace, substepFlags, globalActiveLithologyMask);

                columns.basaltMassKilograms[columnIndex] =
                    std::max(0.0, columns.basaltMassKilograms[columnIndex] + totals.basaltDeltaKilograms);
                columns.felsicMassKilograms[columnIndex] =
                    std::max(0.0, columns.felsicMassKilograms[columnIndex] + totals.felsicDeltaKilograms);
                if (hasAnySurfaceIron) {
                    columns.surfaceIronMassKilograms[columnIndex] =
                        std::max(0.0, columns.surfaceIronMassKilograms[columnIndex] + totals.surfaceIronDeltaKilograms);
                }
                columns.mantleMassKilograms[columnIndex] =
                    std::max(1.0, columns.mantleMassKilograms[columnIndex] + totals.mantleDeltaKilograms);
                columns.crustInternalEnergyJoules[columnIndex] =
                    std::max(0.0, columns.crustInternalEnergyJoules[columnIndex] + totals.crustEnergyDeltaJoules);
                columns.mantleInternalEnergyJoules[columnIndex] =
                    std::max(1.0, columns.mantleInternalEnergyJoules[columnIndex] + totals.mantleEnergyDeltaJoules);

                const double inverseArea = selfSnapshot.inverseAreaPerSquareMeter;
                columns.cratonicKeelThicknessMeters[columnIndex] = std::clamp(
                    columns.cratonicKeelThicknessMeters[columnIndex] + totals.keelVolumeDeltaCubicMeters * inverseArea,
                    0.0, maximumCratonicKeelThicknessMeters);

                if (globalActiveLithologyMask != 0U) {
                    if ((globalActiveLithologyMask & lithologyCoarseFineBit) != 0U) {
                        columns.coarseSiliciclasticMassKilograms[columnIndex] =
                            std::max(0.0, columns.coarseSiliciclasticMassKilograms[columnIndex] +
                                              totals.coarseSiliciclasticDeltaKilograms);
                        columns.fineSiliciclasticMassKilograms[columnIndex] =
                            std::max(0.0, columns.fineSiliciclasticMassKilograms[columnIndex] +
                                              totals.fineSiliciclasticDeltaKilograms);
                    }
                    if ((globalActiveLithologyMask & lithologySoilBit) != 0U) {
                        columns.soilRegolithMassKilograms[columnIndex] = std::max(
                            0.0, columns.soilRegolithMassKilograms[columnIndex] + totals.soilRegolithDeltaKilograms);
                    }
                    if ((globalActiveLithologyMask & lithologyVegetationBit) != 0U) {
                        columns.vegetationCarbonMassKilograms[columnIndex] =
                            std::max(0.0, columns.vegetationCarbonMassKilograms[columnIndex] +
                                              totals.vegetationCarbonDeltaKilograms);
                    }
                    if ((globalActiveLithologyMask & lithologyCarbonateBit) != 0U) {
                        columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] =
                            std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex] +
                                              totals.crustCarbonateDeltaKilograms);
                        if ((globalActiveLithologyMask & lithologyBiogenicCarbonateBit) != 0U) {
                            columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] =
                                std::clamp(columns.biogenicCarbonateCarbonDioxideMassKilograms[columnIndex] +
                                               totals.biogenicCarbonateDeltaKilograms,
                                           0.0, columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
                        }
                    }
                    if ((globalActiveLithologyMask & lithologyEvaporiteBit) != 0U) {
                        columns.evaporiteThicknessMeters[columnIndex] =
                            std::clamp(columns.evaporiteThicknessMeters[columnIndex] +
                                           totals.evaporiteVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumEvaporiteThicknessMeters);
                    }
                    if ((globalActiveLithologyMask & lithologyEdificeBit) != 0U) {
                        columns.maficVolcanicEdificeThicknessMeters[columnIndex] =
                            std::clamp(columns.maficVolcanicEdificeThicknessMeters[columnIndex] +
                                           totals.maficEdificeVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumVolcanicEdificeThicknessMeters);
                        columns.felsicVolcanicEdificeThicknessMeters[columnIndex] =
                            std::clamp(columns.felsicVolcanicEdificeThicknessMeters[columnIndex] +
                                           totals.felsicEdificeVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumVolcanicEdificeThicknessMeters);
                    }
                    if ((globalActiveLithologyMask & lithologyGlacialBit) != 0U) {
                        columns.glacialErosionDepthMeters[columnIndex] =
                            std::clamp(columns.glacialErosionDepthMeters[columnIndex] +
                                           totals.glacialErosionVolumeDeltaCubicMeters * inverseArea,
                                       0.0, planetColumns::maximumGlacialErosionDepthMeters);
                    }
                    if (hasSedimentOrCarbonate) {
                        const double newSedimentMass =
                            planetColumns::computeColumnSedimentMassKilograms(columns, columnIndex);
                        columns.sedimentLithificationFraction[columnIndex] =
                            newSedimentMass > 0.0
                                ? std::clamp((oldLithificationSediment + totals.lithificationSedimentDeltaKilograms) /
                                                 newSedimentMass,
                                             0.0, 1.0)
                                : 0.0;
                    } else if (columns.sedimentLithificationFraction[columnIndex] != 0.0) {
                        columns.sedimentLithificationFraction[columnIndex] = 0.0;
                    }
                    planetColumns::clampColumnRockCycleBounds(columns, columnIndex);
                } else if (columns.sedimentLithificationFraction[columnIndex] != 0.0) {
                    columns.sedimentLithificationFraction[columnIndex] = 0.0;
                }

                const double currentLithosphere = selfSnapshot.lithosphereThicknessMeters;
                const double minimumLithosphere = planetColumns::minimumLithosphereThicknessMeters;
                // Cell-level inflow-sum cap guarantees the H_L^2 advective update stays a strict convex combination
                // within [min(H_L^2), max(H_L^2)] even when multiple edges converge into one column.
                const double lithosphereInflowFraction = totals.totalLithosphereInflowAreaSquareMeters * inverseArea;
                const double lithosphereInflowLimiter =
                    lithosphereInflowFraction > 0.90 ? (0.90 / lithosphereInflowFraction) : 1.0;
                double updatedLithosphere = std::sqrt(std::max(
                    currentLithosphere * currentLithosphere +
                        lithosphereInflowLimiter * totals.lithosphereSquaredAreaDeltaCubicMetersSquared * inverseArea,
                    minimumLithosphere * minimumLithosphere));

                // Pure-shear McKenzie (1978) divergent lithospheric thinning along actively rifting zones and gentle
                // convergent lithospheric thickening under horizontal shortening (div < 0), exact 1.0 under rigid-body
                // rotation on S^2 and capped cleanly at isostaticCompensationDepthMeters.
                const double netAreaDivergence = totals.netOutflowAreaSquareMeters * inverseArea;
                const double divergenceThinning = netAreaDivergence > 0.0 ? std::exp(-netAreaDivergence) : 1.0;
                if (netAreaDivergence > 0.0) {
                    updatedLithosphere *= divergenceThinning;
                } else if (netAreaDivergence < 0.0) {
                    const double convergentThickeningFactor = std::exp(std::min(-0.5 * netAreaDivergence, 0.25));
                    updatedLithosphere *= convergentThickeningFactor;
                }
                columns.lithosphereThicknessMeters[columnIndex] =
                    std::clamp(updatedLithosphere, minimumLithosphere, planetColumns::isostaticCompensationDepthMeters);

                // 2nd-order Darwish-Moukalled MC TVD advective transport of both brittleDamage and lithosphereFabric
                // clamped strictly to the local 1-ring discrete maximum principle (prevents 1st-order sideways fault
                // smearing and preserves razor-sharp fractal coastlines over 4.56 Gyr). Pure-shear divergent
                // asthenosphere upwelling (netAreaDivergence > 0; McKenzie 1978) dilutes ridge-axis damage.
                double updatedDamage =
                    std::clamp(selfSnapshot.brittleDamage + totals.damageAdvectionAreaSumSquareMeters * inverseArea,
                               std::max(0.0, totals.minimumNeighborDamage),
                               std::min(columnFracture::maximumDamageValue, totals.maximumNeighborDamage));
                if (netAreaDivergence > 0.0) {
                    updatedDamage *= divergenceThinning;
                }
                columns.brittleDamage[columnIndex] = updatedDamage;
                columns.lithosphereFabric[columnIndex] = std::clamp(
                    selfSnapshot.lithosphereFabric + totals.fabricAdvectionAreaSumSquareMeters * inverseArea,
                    std::max(-1.0, totals.minimumNeighborFabric), std::min(1.0, totals.maximumNeighborFabric));

                const double newCrustMass = columns.basaltMassKilograms[columnIndex] +
                                            columns.felsicMassKilograms[columnIndex] +
                                            (hasAnySurfaceIron ? columns.surfaceIronMassKilograms[columnIndex] : 0.0);
                if (newCrustMass > 0.0) {
                    columns.crustAgeSeconds[columnIndex] =
                        std::max(0.0, (oldAgeMass + totals.ageMassDeltaKilogramSeconds) / newCrustMass);
                    columns.relaxedCrustalMassPerAreaKilogramsPerSquareMeter[columnIndex] =
                        std::max(0.0, (oldRelaxedMass + totals.relaxedMassDeltaKilograms) * inverseArea);
                }
                recomputeColumnCrustAndMantleTemperaturesWithInverseArea(columns, columnIndex, inverseArea);
                // Keep negative slab buoyancy live inside every CFL substep before arc differentiation reads it.
                columns.slabPullLoadKilogramsPerSquareMeter[columnIndex] =
                    computeColumnNegativeBuoyancyKilogramsPerSquareMeter(columns, columnIndex);
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
