#pragma once

#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::application::catalog {

struct CatalogEmbeddedShaderView {
    const std::uint8_t* dataPointer = nullptr;
    std::size_t byteCount = 0U;

    [[nodiscard]] constexpr bool isEmpty() const noexcept {
        return dataPointer == nullptr || byteCount == 0U;
    }
};

[[nodiscard]] CatalogEmbeddedShaderView findEmbeddedCatalogShader(std::string_view shaderKey) noexcept;

} // namespace derivean::application::catalog
