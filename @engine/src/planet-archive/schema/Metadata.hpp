#pragma once

#include <cstdint>

namespace derivean::engine::planetArchive {

struct Metadata {
    std::uint64_t originRunIdentity = 0U;
    std::uint64_t seed = 42U;
    std::uint32_t initializationVersion = 2U;
    unsigned surfaceRefinements = 4U;
    double mixingAmplitude = 0.05;
    double massKilograms = 5.97217e24;
    double ironMassFraction = 0.30;
    double potentialTemperatureKelvin = 2400.0;

    bool operator==(const Metadata&) const = default;
};

} // namespace derivean::engine::planetArchive
