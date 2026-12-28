#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::engine::regionalLandscape {

[[nodiscard]] inline std::uint8_t packMesoscaleUnitByte(double unitValue) noexcept {
    const double clamped = std::isfinite(unitValue) ? std::clamp(unitValue, 0.0, 1.0) : 0.0;
    return static_cast<std::uint8_t>(std::lround(clamped * 255.0));
}

[[nodiscard]] inline double unpackMesoscaleUnitByte(std::uint8_t packedValue) noexcept {
    constexpr double inverseMaximum = 1.0 / 255.0;
    return static_cast<double>(packedValue) * inverseMaximum;
}

inline constexpr std::uint16_t mesoscaleNodeFlagActiveOutcropSeepage = 1U << 0U;
inline constexpr std::uint16_t mesoscaleNodeFlagSubmerged = 1U << 1U;

// Compact 36-byte solved 16 m mesoscale stratified node storing breakline-preserving elevation offset relative to the
// ~500 m regional baseline, exposed horizon composition & diagenetic state, perched fluid table head, and seepage face.
struct MesoscaleStratifiedNode {
    float mesoscaleElevationDeltaMeters = 0.0f;
    float subsurfaceFluidTableHeadMeters = 0.0f;
    float subsurfaceSaturatedThicknessMeters = 0.0f;
    float seepageFaceDischargeCubicMetersPerSecond = 0.0f;
    std::uint16_t exposedHorizonIndex = 0U;
    std::uint16_t flagsMask = 0U;
    // Constituent mass fractions: 0=mafic, 1=felsic, 2=coarseClastic, 3=fineClastic, 4=carbonate, 5=evaporite, 6=iron.
    std::array<std::uint8_t, 7U> exposedSpeciesFractionBytes{};
    std::uint8_t exposedPorosityByte = 0U;
    std::uint8_t exposedCementationByte = 255U;
    std::uint8_t exposedBrittleDamageByte = 0U;
    std::uint8_t exposedCompetenceByte = 128U;
    std::uint8_t seepageFaceWetnessByte = 0U;
    std::uint8_t breaklineStrengthByte = 0U;
    std::uint8_t reservedPaddingByte = 0U;
    std::uint8_t reservedSecondPaddingByte = 0U;
    std::uint8_t reservedThirdPaddingByte = 0U;
};

static_assert(sizeof(MesoscaleStratifiedNode) == 36U);

struct MesoscaleStratifiedTileData {
    bool uniformZero = true;
    std::uint32_t gridSide = 0U;
    std::uint32_t coreOffset = 0U;
    std::uint32_t coreCells = 0U;
    double nodeSpacingMeters = 0.0;
    std::vector<MesoscaleStratifiedNode> nodes;
};

} // namespace derivean::engine::regionalLandscape
