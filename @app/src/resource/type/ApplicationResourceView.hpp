#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::application {

struct ApplicationResourceView {
    const std::uint8_t* dataPointer = nullptr;
    std::size_t byteCount = 0;

    bool isEmpty() const noexcept {
        return dataPointer == nullptr || byteCount == 0;
    }
};

} // namespace derivean::application
