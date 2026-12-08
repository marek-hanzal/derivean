#pragma once

#include "runner/service/ScopedGpuErrorObserver.hpp"

#include <string>
#include <string_view>

namespace derivean::application::test {

[[nodiscard]] std::string readCurrentSdlError();

[[nodiscard]] bool isUnrecoverableGpuErrorMessage(std::string_view errorMessage);

[[nodiscard]] std::string findFirstUnrecoverableObservedError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view sdlError
);

[[nodiscard]] std::string resolveObservedGpuError(
    const ScopedGpuErrorObserver& errorObserver,
    std::string_view fallbackError = {}
);

} // namespace derivean::application::test
