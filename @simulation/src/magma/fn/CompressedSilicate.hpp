#pragma once

#include "magma/fn/LocalSilicate.hpp"
#include "magma/schema/ReferenceSilicatePhase.hpp"

namespace derivean::simulation::magma {

[[nodiscard]] inline LocalSilicatePhase compressedSilicate(const ReferenceSilicatePhase& parcel,
                                                           double potentialReferenceKelvin, double localReferenceKelvin,
                                                           double response, MeltingInterval interval) noexcept {
    const double compressed =
        localReferenceKelvin + response * (parcel.potentialTemperatureKelvin - potentialReferenceKelvin);
    return equilibrateSilicate(interval, compressed, parcel.meltFraction);
}

} // namespace derivean::simulation::magma
