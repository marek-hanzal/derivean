#pragma once

#include "interior/schema/MantleShell.hpp"
#include "magma/fn/CompressedSilicate.hpp"
#include "magma/fn/ReferenceSilicate.hpp"
#include "magma/schema/SilicateReading.hpp"
#include "world-material/schema/MaterialPortion.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::magma {

[[nodiscard]] inline std::optional<SilicateReading> readSilicate(const world::MaterialPortion& portion,
                                                                 const interior::MantleShell& shell,
                                                                 double referenceTemperature,
                                                                 MeltingInterval interval) {
    const auto reference = evaluateReferenceSilicate(portion.massKilograms, portion.enthalpyJoules);
    if (!reference) {
        return {};
    }
    const auto local = compressedSilicate(*reference, referenceTemperature, shell.referenceTemperatureKelvin,
                                          shell.temperatureResponseToPotentialTemperature, interval);
    if (!(local.temperatureKelvin > 0. && std::isfinite(local.temperatureKelvin))) {
        return {};
    }
    return SilicateReading{reference->potentialTemperatureKelvin, local.temperatureKelvin, local.meltFraction};
}

} // namespace derivean::simulation::magma
