#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/RecordIgneousCrustExtraction.hpp"
#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::simulation::crustEvolution {

// Record coupled subduction slab/arc/erosion thermal & per-lithology radiogenic exchange across
// subductingCell -> overridingCell plus exact equal-mass asthenospheric upper-mantle return flow.
inline void recordSubductionThermalAndRadiogenicExchange(std::uint32_t subductingCell, std::uint32_t overridingCell,
                                                         double basaltMassKilograms, double continentalMassKilograms,
                                                         double accretedSedimentMassKilograms,
                                                         double recycledSedimentMassKilograms,
                                                         double arcFelsicMassKilograms,
                                                         double erodedContinentalMassKilograms,
                                                         CrustThermalExchangeBuffers& buffers) noexcept {
    const double totalSedimentMassKilograms = accretedSedimentMassKilograms + recycledSedimentMassKilograms;
    const double totalSubductedMassKilograms =
        basaltMassKilograms + continentalMassKilograms + totalSedimentMassKilograms;
    if (!buffers.enabled || totalSubductedMassKilograms <= 0.0) {
        return;
    }

    const double subductingEnthalpyJoulesPerKilogram = buffers.crustSpecificEnthalpy[subductingCell];
    const double leavingEnthalpy = totalSubductedMassKilograms * subductingEnthalpyJoulesPerKilogram;
    const double accretedMassKilograms = continentalMassKilograms + accretedSedimentMassKilograms;
    const double recycledToMantleMassKilograms = basaltMassKilograms + recycledSedimentMassKilograms;
    const double accretedEnthalpy = accretedMassKilograms * subductingEnthalpyJoulesPerKilogram;
    // Exact remainder ensures accretedEnthalpy + recycledEnthalpy == leavingEnthalpy to the last bit.
    const double recycledEnthalpy = leavingEnthalpy - accretedEnthalpy;

    const double leavingBasaltRadiogenic = basaltMassKilograms * buffers.basaltSpecificRadiogenic[subductingCell];
    const double leavingContinentalRadiogenic =
        continentalMassKilograms * buffers.continentalSpecificRadiogenic[subductingCell];
    const double leavingSedimentRadiogenic =
        totalSedimentMassKilograms * buffers.sedimentSpecificRadiogenic[subductingCell];
    const double accretedSedimentRadiogenic =
        accretedSedimentMassKilograms * buffers.sedimentSpecificRadiogenic[subductingCell];
    const double recycledSedimentRadiogenic = leavingSedimentRadiogenic - accretedSedimentRadiogenic;
    const double recycledRadiogenic = leavingBasaltRadiogenic + recycledSedimentRadiogenic;

    buffers.crustEnthalpyDeltaJoules[subductingCell] -= leavingEnthalpy;
    buffers.basaltRadiogenicDeltaKilograms[subductingCell] -= leavingBasaltRadiogenic;
    buffers.continentalRadiogenicDeltaKilograms[subductingCell] -= leavingContinentalRadiogenic;
    buffers.sedimentRadiogenicDeltaKilograms[subductingCell] -= leavingSedimentRadiogenic;

    buffers.crustEnthalpyDeltaJoules[overridingCell] += accretedEnthalpy;
    buffers.continentalRadiogenicDeltaKilograms[overridingCell] += leavingContinentalRadiogenic;
    buffers.sedimentRadiogenicDeltaKilograms[overridingCell] += accretedSedimentRadiogenic;

    // Cold subducted oceanic slab and recycled sediment enter overridingCell's mantle wedge, directly chilling the
    // trench upper mantle and contributing their incompatible U/Th/K budget to hydrous subduction-arc flux melting.
    buffers.upperMantleMassDeltaKilograms[overridingCell] += recycledToMantleMassKilograms;
    buffers.upperMantleEnthalpyDeltaJoules[overridingCell] += recycledEnthalpy;
    buffers.upperMantleRadiogenicDeltaKilograms[overridingCell] += recycledRadiogenic;
    buffers.remainingUpperRadiogenicBudgetKilograms[overridingCell] += recycledRadiogenic;
    buffers.slabCoolingDeltaJoules[overridingCell] +=
        recycledEnthalpy - recycledToMantleMassKilograms * buffers.upperSpecificEnthalpy[overridingCell];

    const double slabRecycledSpecificRadiogenic =
        recycledToMantleMassKilograms > 0.0 ? (recycledRadiogenic / recycledToMantleMassKilograms) : 0.0;
    const double effectiveArcSourceRadiogenicRatio =
        std::max(buffers.upperSpecificRadiogenic[overridingCell], slabRecycledSpecificRadiogenic);
    recordUpperMantleToCrustExtraction(overridingCell, arcFelsicMassKilograms,
                                       subductionArcFelsicRadiogenicEnrichmentFactor, effectiveArcSourceRadiogenicRatio,
                                       buffers.continentalRadiogenicDeltaKilograms, buffers);

    if (erodedContinentalMassKilograms > 0.0) {
        const double erodedEnthalpy = erodedContinentalMassKilograms * buffers.crustSpecificEnthalpy[overridingCell];
        const double erodedRadiogenic =
            erodedContinentalMassKilograms * buffers.continentalSpecificRadiogenic[overridingCell];
        buffers.crustEnthalpyDeltaJoules[overridingCell] -= erodedEnthalpy;
        buffers.continentalRadiogenicDeltaKilograms[overridingCell] -= erodedRadiogenic;
        buffers.upperMantleMassDeltaKilograms[overridingCell] += erodedContinentalMassKilograms;
        buffers.upperMantleEnthalpyDeltaJoules[overridingCell] += erodedEnthalpy;
        buffers.upperMantleRadiogenicDeltaKilograms[overridingCell] += erodedRadiogenic;
        buffers.slabCoolingDeltaJoules[overridingCell] +=
            erodedEnthalpy - erodedContinentalMassKilograms * buffers.upperSpecificEnthalpy[overridingCell];
    }

    // Equal-mass Boussinesq asthenospheric upper-mantle return flow from overridingCell -> subductingCell.
    const double returnEnthalpy = totalSubductedMassKilograms * buffers.upperSpecificEnthalpy[overridingCell];
    const double returnRadiogenic = totalSubductedMassKilograms * buffers.upperSpecificRadiogenic[overridingCell];
    buffers.upperMantleMassDeltaKilograms[overridingCell] -= totalSubductedMassKilograms;
    buffers.upperMantleMassDeltaKilograms[subductingCell] += totalSubductedMassKilograms;
    buffers.upperMantleEnthalpyDeltaJoules[overridingCell] -= returnEnthalpy;
    buffers.upperMantleEnthalpyDeltaJoules[subductingCell] += returnEnthalpy;
    buffers.upperMantleRadiogenicDeltaKilograms[overridingCell] -= returnRadiogenic;
    buffers.upperMantleRadiogenicDeltaKilograms[subductingCell] += returnRadiogenic;
}

} // namespace derivean::simulation::crustEvolution
