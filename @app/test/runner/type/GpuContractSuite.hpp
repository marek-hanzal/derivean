#pragma once

#include "runner/type/GpuContractContext.hpp"

#include <string_view>

namespace derivean::application::test {

struct GpuContractSuite {
    std::string_view selector;
    const char* fullTimingLabel = nullptr;
    bool (*run)(const GpuContractContext&) = nullptr;
    bool reportInSummary = false;
    std::string_view selectorAlias{};
};

} // namespace derivean::application::test
