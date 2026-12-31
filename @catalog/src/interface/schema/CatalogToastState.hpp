#pragma once

#include <chrono>
#include <string>

namespace derivean::catalog {

struct CatalogToastState {
    std::string message{};
    bool visible = false;
    std::chrono::steady_clock::time_point expiresAt{};
};

} // namespace derivean::catalog
