#pragma once
#include "initial-mixing-regions/schema/Settings.hpp"
#include <cstdint>

namespace derivean::engine::planetArchive {
struct Metadata {
    std::uint64_t originRunIdentity;
    std::uint64_t seed;
    std::uint32_t initializationVersion;
    unsigned surfaceRefinements;
    double mixingAmplitude = simulation::initialMixing::Settings{}.amplitude;

    bool operator==(const Metadata&) const = default;
};
} // namespace derivean::engine::planetArchive
