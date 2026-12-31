#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::planetPersistence {

enum class SurfaceEditDeltaKind : std::uint8_t {
    Excavate = 0U,
    Deposit = 1U,
    Detonate = 2U,
    Custom = 3U,
};

// Extensible player-authored 3D surface edit delta stored strictly in the separate `.drvsession` file,
// leaving the underlying `.drvplanet` archive immutable (forward-ready for live 3D terrain editing #642).
struct SurfaceEditDeltaRecord {
    std::uint64_t editSequenceIdentifier = 0U;
    SurfaceEditDeltaKind kind = SurfaceEditDeltaKind::Excavate;
    std::int64_t exactTimeWholeSeconds = 0;
    std::uint64_t exactTimeFractionalNumerator = 0U;
    std::uint64_t exactTimeFractionalDenominator = 1U;
    core::Vector3Double surfaceDirection{};
    double radialElevationMeters = 0.0;
    double influenceRadiusMeters = 0.0;
    double materialMassKilograms = 0.0;
    double specificInternalEnergyJoulesPerKilogram = 0.0;
    std::uint32_t materialConstituentIdentifier = 0U;
    std::array<double, 4> auxiliaryParameters{};

    bool operator==(const SurfaceEditDeltaRecord&) const = default;
};

} // namespace derivean::engine::planetPersistence
