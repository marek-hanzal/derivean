#pragma once

#include <cstdint>

namespace derivean::render::proceduralPbrCache {

// Deterministic quantized recipe key used for exact-equality LRU cache lookup with zero hash-collision false hits.
struct MaterialSurfaceRecipeKey {
    std::uint64_t lowPackedParameters = 0U;
    std::uint64_t highPackedParameters = 0U;
    std::uint32_t patternSeed = 0U;
    std::uint32_t reservedPadding = 0U;
    std::uint64_t hashValue = 0U;

    [[nodiscard]] constexpr bool operator==(const MaterialSurfaceRecipeKey& other) const noexcept = default;
};

} // namespace derivean::render::proceduralPbrCache
