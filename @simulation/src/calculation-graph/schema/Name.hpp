#pragma once
#include <string_view>

namespace derivean::simulation::graph {
// Structural names keep the same identity across translation units without a runtime registry.
template <std::size_t length> struct Name {
    char text[length]{};

    consteval Name(const char (&literal)[length]) {
        for (std::size_t index = 0; index < length; ++index) {
            text[index] = literal[index];
        }
    }

    consteval explicit Name(std::string_view view) {
        view.copy(text, length - 1);
    }

    constexpr std::string_view view() const {
        return {text, length - 1};
    }
};
} // namespace derivean::simulation::graph
