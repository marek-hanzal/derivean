// Cohesive Stage C (2 m) anchored 3D voxel fault-overhang and fracture-ledge cavity solver (~325 lines): identifies
// steep damaged dry intact bedrock fault scarps, computes bounded Anderson thrust undercuts and open conjugate
// fissures, and enforces a strict 2-ring solid-cliff anchor DAG + open-mouth verification guaranteeing 0 floating
// roof voxels at 0.25 m voxel resolution (Anderson 1951; Scholz 2002; Hoek & Brown 1997).
#include "regional-crust-cascade/fn/SolveStageCOverhangCavities.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateCrustalFabricHeterogeneity.hpp"
#include "regional-crust-cascade/fn/RegionalTileSolverHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr std::uint8_t invalidAnchorDirection = 4U;

constexpr std::array<int, 4U> cardinalColumnOffset{-1, 1, 0, 0};
constexpr std::array<int, 4U> cardinalRowOffset{0, 0, -1, 1};

[[nodiscard]] inline std::size_t cardinalNeighborIndex(std::uint32_t row, std::uint32_t column,
                                                       std::uint8_t directionSlot) noexcept {
    const std::uint32_t neighborRow =
        static_cast<std::uint32_t>(static_cast<int>(row) + cardinalRowOffset[directionSlot]);
    const std::uint32_t neighborColumn =
        static_cast<std::uint32_t>(static_cast<int>(column) + cardinalColumnOffset[directionSlot]);
    return static_cast<std::size_t>(neighborRow) * sideCells + neighborColumn;
}

} // namespace

void solveStageCOverhangCavities(const RegionalCrustSourceView& sourceView,
                                 std::span<const core::Vector3Double> cellUnitDirections,
                                 std::span<const float> cellSpacingMetersU, std::span<const float> cellSpacingMetersV,
                                 RegionalCrustTile& tileInOut, core::WorkQueue* workQueue) {
    tileInOut.hasOverhangCavities = false;
    tileInOut.overhangFloorElevationMeters.clear();
    tileInOut.overhangCeilingElevationMeters.clear();
    tileInOut.overhangRoofElevationMeters.clear();

    if (tileInOut.key.stage != RegionalCrustTileStage::StageCOutcrop || tileInOut.isTriviallyFlat ||
        cellUnitDirections.size() != totalCells || cellSpacingMetersU.size() != totalCells ||
        cellSpacingMetersV.size() != totalCells || tileInOut.intactElevationMeters.size() != totalCells ||
        tileInOut.elevationMeters.size() != totalCells || tileInOut.granularThicknessMeters.size() != totalCells ||
        tileInOut.rockDamage.size() != totalCells || tileInOut.caprockCompetence.size() != totalCells) {
        return;
    }

    const bool hasFluidGrid = tileInOut.hasMobileFluid && tileInOut.emplacedFluidThicknessMeters.size() == totalCells;
    const bool hasRadiantGrid =
        tileInOut.hasActiveFluidConduit && tileInOut.radiantTemperatureOverrideKelvin.size() == totalCells;
    const bool hasImpactBrecciaGrid = tileInOut.hasImpactBreccia && tileInOut.impactBrecciaDamage.size() == totalCells;

    // Fast pre-check: skip entirely when no cell satisfies dry, damaged, competent exposed-bedrock preconditions.
    bool anyEligibleCell = false;
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (tileInOut.rockDamage[cellIndex] >= 0.25f && tileInOut.granularThicknessMeters[cellIndex] < 0.85f &&
            tileInOut.caprockCompetence[cellIndex] >= 0.35f &&
            (!hasImpactBrecciaGrid || tileInOut.impactBrecciaDamage[cellIndex] <= 0.15f) &&
            (!hasFluidGrid || tileInOut.emplacedFluidThicknessMeters[cellIndex] <= 0.005f) &&
            (!hasRadiantGrid || tileInOut.radiantTemperatureOverrideKelvin[cellIndex] < 900.0f)) {
            anyEligibleCell = true;
            break;
        }
    }
    if (!anyEligibleCell) {
        return;
    }

    const CrustalFabricBasisSet fabricBasis = buildCrustalFabricBasisSet(resolveRegionalCrustFabricSeed(sourceView));
    const double planetRadiusMeters = std::max(sourceView.planetRadiusMeters, 1'000.0);
    const std::uint64_t shelterBaySeed = fabricBasis.microSeed ^ 0x517CC1B727220A95ULL;

    std::vector<std::uint8_t> candidateAnchorDirection(totalCells, invalidAnchorDirection);
    std::vector<float> candidateFloor(totalCells, 0.0f);
    std::vector<float> candidateCeiling(totalCells, 0.0f);
    std::vector<float> candidateRoof(totalCells, 0.0f);

    // Pass 1 (stencil radius 1): identify steep damaged intact bedrock faces and compute anchored cavity geometry.
    runRegionalTileRowBatches(sideCells, workQueue, [&](std::uint32_t beginRow, std::uint32_t endRow) noexcept {
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            if (row < 2U || row + 2U >= sideCells) {
                continue;
            }
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 2U; column + 2U < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float damage = tileInOut.rockDamage[center];
                const float granular = tileInOut.granularThicknessMeters[center];
                const float competence = tileInOut.caprockCompetence[center];
                if (damage < 0.25f || granular >= 0.85f || competence < 0.35f) {
                    continue;
                }
                if (hasImpactBrecciaGrid && tileInOut.impactBrecciaDamage[center] > 0.15f) {
                    continue;
                }
                if ((hasFluidGrid && tileInOut.emplacedFluidThicknessMeters[center] > 0.005f) ||
                    (hasRadiantGrid && tileInOut.radiantTemperatureOverrideKelvin[center] >= 900.0f)) {
                    continue;
                }

                const float spacingU = std::max(cellSpacingMetersU[center], 0.5f);
                const float spacingV = std::max(cellSpacingMetersV[center], 0.5f);
                const float centerIntact = tileInOut.intactElevationMeters[center];
                const float centerElevation = tileInOut.elevationMeters[center];

                const float slopeU =
                    0.5f *
                    (tileInOut.intactElevationMeters[center + 1U] - tileInOut.intactElevationMeters[center - 1U]) /
                    spacingU;
                const float slopeV = 0.5f *
                                     (tileInOut.intactElevationMeters[center + sideCells] -
                                      tileInOut.intactElevationMeters[center - sideCells]) /
                                     spacingV;
                const float intactSlope = std::hypot(slopeU, slopeV);
                if (intactSlope < 0.85f) {
                    continue;
                }

                // Locate highest solid uphill hanging-wall neighbor and lowest open footwall neighbor.
                std::uint8_t bestUphillSlot = invalidAnchorDirection;
                float highestUphillElevation = centerIntact;
                float lowestDownhillElevation = centerElevation;
                for (std::uint8_t slot = 0U; slot < 4U; ++slot) {
                    const std::size_t neighbor = cardinalNeighborIndex(row, column, slot);
                    const float neighborIntact = tileInOut.intactElevationMeters[neighbor];
                    const float neighborElevation = tileInOut.elevationMeters[neighbor];
                    if (neighborIntact > highestUphillElevation) {
                        highestUphillElevation = neighborIntact;
                        bestUphillSlot = slot;
                    }
                    lowestDownhillElevation = std::min(lowestDownhillElevation, neighborElevation);
                }
                if (bestUphillSlot == invalidAnchorDirection) {
                    continue;
                }
                const std::size_t uphillIndex = cardinalNeighborIndex(row, column, bestUphillSlot);
                if (tileInOut.caprockCompetence[uphillIndex] < 0.35f ||
                    (hasFluidGrid && tileInOut.emplacedFluidThicknessMeters[uphillIndex] > 0.005f) ||
                    (hasRadiantGrid && tileInOut.radiantTemperatureOverrideKelvin[uphillIndex] >= 900.0f)) {
                    continue;
                }

                const float uphillEdgeElevation = 0.5f * (centerElevation + tileInOut.elevationMeters[uphillIndex]);
                const float downhillEdgeElevation = 0.5f * (lowestDownhillElevation + centerElevation);
                // Require >= 1.75 m between open footwall lip and uphill cliff edge so >= 0.75 m cavity + >= 1.00 m
                // horizontal solid cliff anchor weld holds everywhere (even under sub-2m impact pits).
                const float availableVerticalSpan = uphillEdgeElevation - downhillEdgeElevation;
                if (availableVerticalSpan < 1.75f) {
                    continue;
                }

                // Along-strike rock-bay vs load-bearing pillar modulation (18 m scale) breaks overhangs into natural
                // geological shelters & fractured ledges separated by solid bedrock buttress pillars.
                const double bayModulation = evaluateRotatedSphericalScalarField3D(
                    cellUnitDirections[center], planetRadiusMeters, 18.0, fabricBasis.microRotation, shelterBaySeed);
                if (bayModulation < -0.25) {
                    continue;
                }

                const bool isThrustUndercut = intactSlope >= 1.15f && availableVerticalSpan >= 2.75f;
                const float desiredHeadroomMeters =
                    isThrustUndercut ? std::clamp(1.35f + 1.10f * (intactSlope - 0.85f) + 0.85f * damage, 1.50f, 3.50f)
                                     : std::clamp(0.75f + 1.20f * (intactSlope - 0.85f) + 0.55f * damage, 0.75f, 2.25f);
                const float roofThicknessMeters = isThrustUndercut
                                                      ? std::clamp(1.25f + 0.85f * competence, 1.25f, 2.25f)
                                                      : std::clamp(1.25f + 0.60f * competence, 1.25f, 1.85f);

                const float floorMeters = downhillEdgeElevation;
                const float maximumAnchoredCeilingMeters = uphillEdgeElevation - 1.00f;
                float ceilingMeters = std::min(maximumAnchoredCeilingMeters, floorMeters + desiredHeadroomMeters);
                const float roofMeters = std::min(tileInOut.elevationMeters[uphillIndex] - 0.25f,
                                                  std::max(centerElevation, ceilingMeters + roofThicknessMeters));
                ceilingMeters = std::min(ceilingMeters, roofMeters - 1.25f);
                if (ceilingMeters - floorMeters < 0.75f || roofMeters - ceilingMeters < 1.25f) {
                    continue;
                }

                candidateAnchorDirection[center] = bestUphillSlot;
                candidateFloor[center] = floorMeters;
                candidateCeiling[center] = ceilingMeters;
                candidateRoof[center] = roofMeters;
            }
        }
    });

    // Pass 2a (stencil radius 1): 1st-ring direct solid-cliff anchor (uphill neighbor is strictly solid non-gap rock).
    std::vector<std::uint8_t> anchorRing(totalCells, 0U);
    for (std::uint32_t row = 2U; row + 2U < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 2U; column + 2U < sideCells; ++column) {
            const std::size_t center = rowOffset + column;
            const std::uint8_t directionSlot = candidateAnchorDirection[center];
            if (directionSlot == invalidAnchorDirection) {
                continue;
            }
            const std::size_t uphillIndex = cardinalNeighborIndex(row, column, directionSlot);
            if (candidateAnchorDirection[uphillIndex] == invalidAnchorDirection) {
                const float uphillEdge =
                    0.5f * (tileInOut.elevationMeters[center] + tileInOut.elevationMeters[uphillIndex]);
                if (uphillEdge >= candidateCeiling[center] + 1.00f &&
                    tileInOut.elevationMeters[uphillIndex] >= candidateRoof[center]) {
                    anchorRing[center] = 1U;
                }
            }
        }
    }

    // Pass 2b (stencil radius 1): optional 2nd-ring deep inclined undercut (<= 4.0 m) welded >= 1.00 m into ring-1
    // roof; candidates failing the roof weld stay permanently solid rock buttresses.
    std::vector<std::uint8_t> rejectedSolidButtress(totalCells, 0U);
    for (std::uint32_t row = 2U; row + 2U < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 2U; column + 2U < sideCells; ++column) {
            const std::size_t center = rowOffset + column;
            if (anchorRing[center] != 0U || candidateAnchorDirection[center] == invalidAnchorDirection) {
                continue;
            }
            const std::size_t uphillIndex = cardinalNeighborIndex(row, column, candidateAnchorDirection[center]);
            if (anchorRing[uphillIndex] == 1U) {
                const float overlapBottom = std::max(candidateCeiling[center], candidateCeiling[uphillIndex]);
                const float overlapTop = std::min(candidateRoof[center], candidateRoof[uphillIndex]);
                if (overlapTop - overlapBottom >= 1.00f) {
                    anchorRing[center] = 2U;
                } else {
                    rejectedSolidButtress[center] = 1U;
                }
            }
        }
    }

    // Pass 2b2 (stencil radius 1): allow steep cliff faces directly downhill of a permanently solid rejected buttress
    // to anchor cleanly as ring-1 cavities welded >= 1.00 m into that solid rock face.
    for (std::uint32_t row = 2U; row + 2U < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 2U; column + 2U < sideCells; ++column) {
            const std::size_t center = rowOffset + column;
            const std::uint8_t directionSlot = candidateAnchorDirection[center];
            if (anchorRing[center] != 0U || rejectedSolidButtress[center] != 0U ||
                directionSlot == invalidAnchorDirection) {
                continue;
            }
            const std::size_t uphillIndex = cardinalNeighborIndex(row, column, directionSlot);
            if (rejectedSolidButtress[uphillIndex] != 0U) {
                const float uphillEdge =
                    0.5f * (tileInOut.elevationMeters[center] + tileInOut.elevationMeters[uphillIndex]);
                if (uphillEdge >= candidateCeiling[center] + 1.00f &&
                    tileInOut.elevationMeters[uphillIndex] >= candidateRoof[center]) {
                    anchorRing[center] = 1U;
                }
            }
        }
    }

    // Pass 2c (stencil radius 1): verify every accepted cavity opens cleanly to exterior footwall or outer cavity.
    std::vector<std::uint8_t> openVerified = anchorRing;
    for (std::uint32_t row = 2U; row + 2U < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 2U; column + 2U < sideCells; ++column) {
            const std::size_t center = rowOffset + column;
            if (anchorRing[center] == 0U) {
                continue;
            }
            bool hasOpenEntrance = false;
            for (std::uint8_t slot = 0U; slot < 4U; ++slot) {
                const std::size_t neighbor = cardinalNeighborIndex(row, column, slot);
                if (anchorRing[neighbor] == 0U) {
                    const float sharedEdge =
                        0.5f * (tileInOut.elevationMeters[center] + tileInOut.elevationMeters[neighbor]);
                    if (sharedEdge <= candidateFloor[center] + 0.25f) {
                        hasOpenEntrance = true;
                        break;
                    }
                } else {
                    const float cavityOverlap = std::min(candidateCeiling[center], candidateCeiling[neighbor]) -
                                                std::max(candidateFloor[center], candidateFloor[neighbor]);
                    if (cavityOverlap >= 0.75f) {
                        hasOpenEntrance = true;
                        break;
                    }
                }
            }
            if (!hasOpenEntrance) {
                openVerified[center] = 0U;
            }
        }
    }

    // Re-verify ring-2 anchors remain live after open-mouth pruning (maintains strict DAG 2 -> 1 -> solid cliff).
    bool anyAcceptedOverhang = false;
    for (std::uint32_t row = 2U; row + 2U < sideCells; ++row) {
        const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
        for (std::uint32_t column = 2U; column + 2U < sideCells; ++column) {
            const std::size_t center = rowOffset + column;
            if (openVerified[center] == 2U) {
                const std::size_t uphillIndex = cardinalNeighborIndex(row, column, candidateAnchorDirection[center]);
                if (openVerified[uphillIndex] != 1U) {
                    openVerified[center] = 0U;
                }
            }
            if (openVerified[center] != 0U) {
                anyAcceptedOverhang = true;
            }
        }
    }
    if (!anyAcceptedOverhang) {
        return;
    }

    tileInOut.hasOverhangCavities = true;
    tileInOut.overhangFloorElevationMeters.assign(totalCells, 0.0f);
    tileInOut.overhangCeilingElevationMeters.assign(totalCells, 0.0f);
    tileInOut.overhangRoofElevationMeters.assign(totalCells, 0.0f);
    for (std::size_t cellIndex = 0U; cellIndex < totalCells; ++cellIndex) {
        if (openVerified[cellIndex] != 0U) {
            tileInOut.overhangFloorElevationMeters[cellIndex] = candidateFloor[cellIndex];
            tileInOut.overhangCeilingElevationMeters[cellIndex] = candidateCeiling[cellIndex];
            tileInOut.overhangRoofElevationMeters[cellIndex] = candidateRoof[cellIndex];
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
