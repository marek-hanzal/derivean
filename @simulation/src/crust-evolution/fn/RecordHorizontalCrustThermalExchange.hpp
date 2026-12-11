#pragma once

#include "crust-evolution/schema/CrustThermalExchangeBuffers.hpp"

#include <cstdint>

namespace derivean::simulation::crustEvolution {

// Move crust enthalpy & per-lithology radiogenic HPE from donor -> receiver and apply equal-mass Boussinesq
// asthenospheric upper-mantle return flow from receiver -> donor (preserving local m_upper + m_crust, total enthalpy,
// and each lithology's own HPE without cross-contaminating basalt, felsic crust, and sediment).
inline void recordHorizontalCrustAndReturnFlowExchange(std::uint32_t donorCell, std::uint32_t receiverCell,
                                                       double movedBasaltMassKilograms,
                                                       double movedContinentalMassKilograms,
                                                       double movedSedimentMassKilograms,
                                                       CrustThermalExchangeBuffers& buffers) noexcept {
    const double totalMovedMassKilograms =
        movedBasaltMassKilograms + movedContinentalMassKilograms + movedSedimentMassKilograms;
    if (!buffers.enabled || totalMovedMassKilograms <= 0.0) {
        return;
    }
    const double movedCrustEnthalpy = totalMovedMassKilograms * buffers.crustSpecificEnthalpy[donorCell];
    const double movedBasaltRadiogenic = movedBasaltMassKilograms * buffers.basaltSpecificRadiogenic[donorCell];
    const double movedContinentalRadiogenic =
        movedContinentalMassKilograms * buffers.continentalSpecificRadiogenic[donorCell];
    const double movedSedimentRadiogenic = movedSedimentMassKilograms * buffers.sedimentSpecificRadiogenic[donorCell];
    buffers.crustEnthalpyDeltaJoules[donorCell] -= movedCrustEnthalpy;
    buffers.crustEnthalpyDeltaJoules[receiverCell] += movedCrustEnthalpy;
    buffers.basaltRadiogenicDeltaKilograms[donorCell] -= movedBasaltRadiogenic;
    buffers.basaltRadiogenicDeltaKilograms[receiverCell] += movedBasaltRadiogenic;
    buffers.continentalRadiogenicDeltaKilograms[donorCell] -= movedContinentalRadiogenic;
    buffers.continentalRadiogenicDeltaKilograms[receiverCell] += movedContinentalRadiogenic;
    buffers.sedimentRadiogenicDeltaKilograms[donorCell] -= movedSedimentRadiogenic;
    buffers.sedimentRadiogenicDeltaKilograms[receiverCell] += movedSedimentRadiogenic;

    const double returnEnthalpy = totalMovedMassKilograms * buffers.upperSpecificEnthalpy[receiverCell];
    const double returnRadiogenic = totalMovedMassKilograms * buffers.upperSpecificRadiogenic[receiverCell];
    buffers.upperMantleMassDeltaKilograms[receiverCell] -= totalMovedMassKilograms;
    buffers.upperMantleMassDeltaKilograms[donorCell] += totalMovedMassKilograms;
    buffers.upperMantleEnthalpyDeltaJoules[receiverCell] -= returnEnthalpy;
    buffers.upperMantleEnthalpyDeltaJoules[donorCell] += returnEnthalpy;
    buffers.upperMantleRadiogenicDeltaKilograms[receiverCell] -= returnRadiogenic;
    buffers.upperMantleRadiogenicDeltaKilograms[donorCell] += returnRadiogenic;
}

} // namespace derivean::simulation::crustEvolution
