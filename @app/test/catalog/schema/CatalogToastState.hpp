#pragma once

#include <chrono>
#include <string>

namespace derivean::application::catalog {

struct CatalogToastState {
    std::string message{};
    bool isError = false;
    bool visible = false;
    std::chrono::steady_clock::time_point expiresAt{};
};

} // namespace derivean::application::catalog
